#include "sdp/sdpb_client.hpp"

#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cerrno>
#include <chrono>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

extern char** environ;

namespace voa::sdp {

namespace {

using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point t0) {
    return std::chrono::duration<double>(clock_type::now() - t0).count();
}

// The child's environment: ours, minus DISPLAY (OpenMPI's hwloc probes X11 and prints noise), plus
// settings that keep one solve on one core.
std::vector<std::string> child_environment() {
    std::vector<std::string> env;
    for (char** e = environ; *e != nullptr; ++e) {
        const std::string kv = *e;
        if (kv.rfind("DISPLAY=", 0) == 0 || kv.rfind("HWLOC_COMPONENTS=", 0) == 0 ||
            kv.rfind("OPENBLAS_NUM_THREADS=", 0) == 0 || kv.rfind("OMP_NUM_THREADS=", 0) == 0)
            continue;
        env.push_back(kv);
    }
    env.emplace_back("HWLOC_COMPONENTS=-gl");
    env.emplace_back("OPENBLAS_NUM_THREADS=1");
    env.emplace_back("OMP_NUM_THREADS=1");
    return env;
}

void write_all(int fd, const std::string& s) {
    size_t off = 0;
    while (off < s.size()) {
        const ssize_t n = ::write(fd, s.data() + off, s.size() - off);
        if (n < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("write to voa-sdpb: ") + std::strerror(errno));
        }
        off += static_cast<size_t>(n);
    }
}

}  // namespace

const char* to_string(Death d) {
    switch (d) {
        case Death::none: return "none";
        case Death::timeout: return "timeout";
        case Death::signal: return "signal";
        case Death::exited: return "exited";
    }
    return "?";
}

SdpbProcess::SdpbProcess(SdpbProcessOptions opts) : opts_(std::move(opts)) {}

SdpbProcess::~SdpbProcess() { stop(); }

void SdpbProcess::start() {
    int in_pipe[2], out_pipe[2];  // in: parent -> child stdin; out: child stdout -> parent
    if (pipe2(in_pipe, O_CLOEXEC) != 0 || pipe2(out_pipe, O_CLOEXEC) != 0)
        throw std::runtime_error(std::string("pipe: ") + std::strerror(errno));

    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_adddup2(&fa, in_pipe[0], STDIN_FILENO);
    posix_spawn_file_actions_adddup2(&fa, out_pipe[1], STDOUT_FILENO);

    const std::string prec = std::to_string(opts_.precision);
    // --parent: the child exits when this process is gone (its watchdog polls getppid), so a SIGKILLed worker leaves
    // no SDPB solving.
    const std::string parent = std::to_string(::getpid());
    std::vector<char*> argv = {const_cast<char*>(opts_.executable.c_str()), const_cast<char*>("--precision"),
                               const_cast<char*>(prec.c_str()), const_cast<char*>("--parent"),
                               const_cast<char*>(parent.c_str()), nullptr};
    std::vector<std::string> env = child_environment();
    std::vector<char*> envp;
    for (auto& s : env) envp.push_back(s.data());
    envp.push_back(nullptr);

    // Each child in its own session: with autogroup scheduling the kernel shares CPU per session, so the
    // children of one worker would otherwise share a single process's share between them. The --parent watchdog, not
    // the session, ties the child's life to this process.
    posix_spawnattr_t attr;
    posix_spawnattr_init(&attr);
#ifdef POSIX_SPAWN_SETSID
    posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETSID);
#endif
    pid_t pid = -1;
    const int rc = opts_.executable.find('/') == std::string::npos
                       ? posix_spawnp(&pid, opts_.executable.c_str(), &fa, &attr, argv.data(), envp.data())
                       : posix_spawn(&pid, opts_.executable.c_str(), &fa, &attr, argv.data(), envp.data());
    posix_spawnattr_destroy(&attr);
    posix_spawn_file_actions_destroy(&fa);
    ::close(in_pipe[0]);
    ::close(out_pipe[1]);
    if (rc != 0) {
        ::close(in_pipe[1]);
        ::close(out_pipe[0]);
        throw std::runtime_error("cannot start " + opts_.executable + ": " + std::strerror(rc));
    }
    pid_ = pid;
    to_child_ = in_pipe[1];
    from_child_ = out_pipe[0];
    buffer_.clear();

    std::string resp;
    int sig = 0, status = 0;
    const Death d = roundtrip(R"({"op":"hello"})", opts_.hello_timeout_s, resp, sig, status);
    if (d != Death::none)
        throw std::runtime_error(std::string("voa-sdpb failed to start (") + to_string(d) + ", signal " +
                                 std::to_string(sig) + ", exit " + std::to_string(status) + ")");
    const json hello = json::parse(resp);
    if (!hello.value("ok", false) || hello.value("requested_precision", size_t{0}) != opts_.precision)
        throw std::runtime_error("voa-sdpb handshake failed: " + resp);
    version_ = hello.value("version", "");
}

void SdpbProcess::kill_child() {
    if (pid_ <= 0) return;
    ::kill(pid_, SIGKILL);
    int sig = 0, status = 0;
    reap(sig, status, true);
}

void SdpbProcess::stop() {
    if (pid_ <= 0) return;
    try {
        write_all(to_child_, "{\"op\":\"quit\"}\n");
    } catch (...) {
    }
    // Give it a moment to exit cleanly, then kill.
    for (int i = 0; i < 50; ++i) {
        int st = 0;
        if (::waitpid(pid_, &st, WNOHANG) == pid_) {
            pid_ = -1;
            break;
        }
        ::usleep(20000);
    }
    if (pid_ > 0) kill_child();
    if (to_child_ >= 0) ::close(to_child_);
    if (from_child_ >= 0) ::close(from_child_);
    to_child_ = from_child_ = -1;
}

Death SdpbProcess::reap(int& sig, int& status, bool we_killed) {
    int st = 0;
    while (::waitpid(pid_, &st, 0) < 0 && errno == EINTR) {
    }
    pid_ = -1;
    if (to_child_ >= 0) ::close(to_child_);
    if (from_child_ >= 0) ::close(from_child_);
    to_child_ = from_child_ = -1;
    if (WIFSIGNALED(st)) {
        sig = WTERMSIG(st);
        return we_killed ? Death::timeout : Death::signal;
    }
    status = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
    return Death::exited;
}

Death SdpbProcess::roundtrip(const std::string& request, double timeout_s, std::string& response, int& sig,
                             int& status) {
    try {
        write_all(to_child_, request + "\n");
    } catch (...) {
        return reap(sig, status, false);  // the child is gone (EPIPE)
    }
    const auto t0 = clock_type::now();
    for (;;) {
        const auto nl = buffer_.find('\n');
        if (nl != std::string::npos) {
            response = buffer_.substr(0, nl);
            buffer_.erase(0, nl + 1);
            return Death::none;
        }
        const double left = timeout_s - seconds_since(t0);
        if (left <= 0) {
            ::kill(pid_, SIGKILL);
            return reap(sig, status, true);
        }
        pollfd pfd{from_child_, POLLIN, 0};
        const int ms = left > 3600 ? 3600 * 1000 : static_cast<int>(left * 1000) + 1;
        const int pr = ::poll(&pfd, 1, ms);
        if (pr < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("poll: ") + std::strerror(errno));
        }
        if (pr == 0) continue;  // re-check the deadline
        char buf[65536];
        const ssize_t n = ::read(from_child_, buf, sizeof buf);
        if (n < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("read: ") + std::strerror(errno));
        }
        if (n == 0) return reap(sig, status, false);  // EOF: the child died
        buffer_.append(buf, static_cast<size_t>(n));
    }
}

SolveOutcome SdpbProcess::solve(const json& pmp, const json& options, double timeout_s) {
    const auto t0 = clock_type::now();
    if (pid_ <= 0) start();
    const long id = next_id_++;
    const json req = {{"op", "solve"}, {"id", id}, {"pmp", pmp}, {"options", options}};
    SolveOutcome out;
    std::string resp;
    out.death = roundtrip(req.dump(), timeout_s, resp, out.signal, out.exit_status);
    out.seconds = seconds_since(t0);
    if (out.death != Death::none) return out;
    const json r = json::parse(resp);
    if (r.value("id", -1L) != id) throw std::runtime_error("voa-sdpb answered request " + r.value("id", json()).dump());
    out.ok = r.value("ok", false);
    if (out.ok)
        out.solution = r.at("solution");
    else
        out.error = r.value("error", "");
    return out;
}

}  // namespace voa::sdp
