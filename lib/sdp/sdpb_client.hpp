#pragma once
// Client side of the voa-sdpb child process (doc/architecture.md).
//
// A module owns one SdpbProcess per precision. Each solve sends one request line and waits for the
// response with a deadline. A hang is killed (SIGKILL) and reported as Death::timeout; a child that
// dies by itself is reported with its signal or exit status. The caller decides what that means:
// a numerical SDPB failure (response with ok == false) follows the outcome rules of the Python original, while a
// resource death (killed by a signal, e.g. by the OOM killer, or SIGBUS on shared memory) must
// requeue the job, never be recorded as "undecided".
#include <sys/types.h>

#include <atomic>
#include <optional>
#include <string>

#include "nlohmann/json.hpp"

namespace voa::sdp {

using nlohmann::json;

enum class Death {
    none,     // the child answered
    timeout,  // no answer before the deadline: killed by us
    signal,   // the child was killed by a signal it did not get from us (OOM killer, SIGBUS, SIGSEGV, ...)
    exited,   // the child exited (status in exit_status) without answering
};

const char* to_string(Death d);

struct SolveOutcome {
    Death death = Death::none;
    int signal = 0;       // for Death::signal
    int exit_status = 0;  // for Death::exited
    bool ok = false;      // the child's "ok" field (meaningful when death == none)
    std::string error;    // the child's error text when !ok (e.g. SDPB's Cholesky failure)
    json solution;        // when ok: terminate_reason, objectives, errors, y, (z), iterations, ...
    double seconds = 0;
};

struct SdpbProcessOptions {
    std::string executable = "voa-sdpb";  // resolved through PATH when it has no '/'
    size_t precision = 768;
    // Startup handshake deadline.
    double hello_timeout_s = 60;
};

class SdpbProcess {
public:
    explicit SdpbProcess(SdpbProcessOptions opts);
    ~SdpbProcess();
    SdpbProcess(const SdpbProcess&) = delete;
    SdpbProcess& operator=(const SdpbProcess&) = delete;

    // Solves one PMP. `pmp` and `options` use the field names of the sdpb-python shim; numbers are
    // decimal strings. The child is (re)started on demand, so a dead child costs one restart.
    SolveOutcome solve(const json& pmp, const json& options, double timeout_s);

    // The running child's pid, or -1.
    pid_t pid() const { return pid_.load(); }
    size_t precision() const { return opts_.precision; }
    // SDPB version reported by the child at the last handshake.
    const std::string& sdpb_version() const { return version_; }

    // Kills the child (if any) immediately; the next solve() restarts it.
    void kill_child();

private:
    void start();
    void stop();  // polite quit, then kill
    // Sends one line and reads one line; returns the death kind (none on success).
    Death roundtrip(const std::string& request, double timeout_s, std::string& response, int& sig, int& status);
    Death reap(int& sig, int& status, bool we_killed);

    SdpbProcessOptions opts_;
    std::atomic<pid_t> pid_{-1};  // read by other threads (e.g. a watchdog)
    int to_child_ = -1;
    int from_child_ = -1;
    std::string buffer_;
    std::string version_;
    long next_id_ = 1;
};

}  // namespace voa::sdp
