#include "engine/worker.hpp"

#include <signal.h>
#include <unistd.h>

#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <mutex>
#include <thread>

#include "engine/config.hpp"

namespace voa::engine {

namespace {
std::atomic<bool> g_stop{false};
extern "C" void on_signal(int) { g_stop.store(true); }

void install_signal_handlers() {
    struct sigaction sa {};
    sa.sa_handler = on_signal;
    sigemptyset(&sa.sa_mask);
    sigaction(SIGTERM, &sa, nullptr);
    sigaction(SIGINT, &sa, nullptr);
    signal(SIGPIPE, SIG_IGN);
}

// Sleeps up to `s` seconds, waking early on stop.
void interruptible_sleep(int s) {
    for (int i = 0; i < s * 10 && !g_stop.load(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(100));
}
}  // namespace

void install_worker_signals() { install_signal_handlers(); }
const std::atomic<bool>& worker_stop_flag() { return g_stop; }
void sleep_unless_stopped(int s) { interruptible_sleep(s); }

std::int64_t unix_now() { return static_cast<std::int64_t>(std::time(nullptr)); }

void log_line(const WorkerOptions& o, const std::string& msg) {
    char buf[32];
    const std::time_t t = std::time(nullptr);
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    std::fprintf(stderr, "%s %s %s %s\n", buf, o.module.c_str(), o.owner.c_str(), msg.c_str());
    std::fflush(stderr);
}

// ---------------------------------------------------------------- JobContext
JobContext::JobContext(Db& db, Queue& q, const CheckpointStore& ck, Lease lease, json params,
                       std::chrono::steady_clock::time_point deadline, const std::atomic<bool>& stop,
                       const std::atomic<bool>& lost)
    : db_(db), q_(q), ck_(ck), lease_(std::move(lease)), params_(std::move(params)), deadline_(deadline), stop_(stop),
      lost_(lost), last_ck_(lease_.checkpoint) {}

bool JobContext::should_yield() const {
    return stop_.load() || lost_.load() || std::chrono::steady_clock::now() >= deadline_;
}

double JobContext::seconds_left() const {
    return std::chrono::duration<double>(deadline_ - std::chrono::steady_clock::now()).count();
}

std::optional<std::string> JobContext::load_checkpoint() const {
    if (!lease_.checkpoint) return std::nullopt;
    return CheckpointStore::read(*lease_.checkpoint);
}

void JobContext::save_checkpoint(const std::string& bytes) {
    if (lost_.load()) throw LeaseLost();
    const std::string key = lease_.module + "-" + std::to_string(lease_.job_id);
    const std::string path = ck_.write(key, lease_.epoch, bytes);
    if (!q_.set_checkpoint(lease_, path, unix_now())) throw LeaseLost();
    last_ck_ = path;
}

void JobContext::commit(const std::function<void(Db&)>& write) {
    if (lost_.load() || !q_.commit_chunk(lease_, write)) throw LeaseLost();
}

// ---------------------------------------------------------------- the loop
int run_queue_worker(const WorkerOptions& o, const JobFn& fn) {
    install_signal_handlers();
    Db db(o.db_path);
    Queue q(db, o.policy);
    const CheckpointStore ck(o.checkpoint_root);
    if (const int n = q.release_owner(o.owner, unix_now()); n > 0)
        log_line(o, "released " + std::to_string(n) + " job(s) still leased to this worker (it restarted)");
    log_line(o, "started (db " + o.db_path + ", config " + o.config_hash.substr(0, 12) + ")");
    int jobs = 0;
    while (!g_stop.load()) {
        if (const int n = q.reclaim_expired(unix_now()); n > 0) log_line(o, "reclaimed " + std::to_string(n) + " expired lease(s)");
        if (ck.free_bytes() < o.min_free_bytes) {
            log_line(o, "paused: less than " + std::to_string(o.min_free_bytes >> 20) + " MB free under " + ck.root());
            interruptible_sleep(o.poll_s * 6);
            continue;
        }
        auto lease = q.claim(o.module, o.owner, unix_now());
        if (!lease) {
            if (o.once) break;
            interruptible_sleep(o.poll_s);
            continue;
        }
        json params = o.config;
        try {
            deep_merge(params, json::parse(lease->params.empty() ? "{}" : lease->params));
        } catch (const std::exception& e) {
            q.fail(*lease, std::string("bad job params: ") + e.what(), unix_now());
            continue;
        }
        log_line(o, "job " + std::to_string(lease->job_id) + " target " + std::to_string(lease->target_id) + " epoch " +
                        std::to_string(lease->epoch) + " round " + std::to_string(lease->rounds) +
                        (lease->checkpoint ? " (resuming)" : ""));
        std::atomic<bool> lost{false};
        std::atomic<bool> done{false};
        std::mutex mu;
        std::condition_variable cv;
        // Heartbeats on their own connection, so a long module transaction never delays them.
        std::thread hb([&] {
            Db hdb(o.db_path);
            Queue hq(hdb, o.policy);
            std::unique_lock<std::mutex> lk(mu);
            while (!cv.wait_for(lk, std::chrono::seconds(o.heartbeat_s), [&] { return done.load(); })) {
                try {
                    if (!hq.heartbeat(*lease, unix_now())) {
                        lost.store(true);
                        return;
                    }
                } catch (const std::exception& e) {
                    log_line(o, std::string("heartbeat error: ") + e.what());
                }
            }
        });
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(lease->budget_s);
        JobContext ctx(db, q, ck, *lease, std::move(params), deadline, g_stop, lost);
        JobReturn ret;
        try {
            ret = fn(ctx);
        } catch (const LeaseLost&) {
            lost.store(true);
        } catch (const std::exception& e) {
            ret = {Outcome::failed, e.what()};
        }
        {
            std::lock_guard<std::mutex> lk(mu);
            done.store(true);
        }
        cv.notify_all();
        hb.join();
        const auto now = unix_now();
        if (lost.load()) {
            log_line(o, "job " + std::to_string(lease->job_id) + ": lease lost, output dropped");
        } else if (ret.outcome == Outcome::done) {
            const bool ok = q.finish(*lease, now, ctx.final_results());
            log_line(o, "job " + std::to_string(lease->job_id) + (ok ? " done" : ": lease lost at finish, output dropped"));
        } else if (ret.outcome == Outcome::yield) {
            const bool ok = g_stop.load() ? q.yield_stop(*lease, ctx.last_checkpoint(), now)
                                          : q.yield_budget(*lease, ctx.last_checkpoint(), now);
            log_line(o, "job " + std::to_string(lease->job_id) + (g_stop.load() ? " stopped" : " budget spent") +
                            (ok ? ", requeued" : ": lease lost"));
        } else {
            q.fail(*lease, ret.error, now);
            log_line(o, "job " + std::to_string(lease->job_id) + " failed: " + ret.error);
        }
        if (o.max_jobs > 0 && ++jobs >= o.max_jobs) break;
    }
    log_line(o, g_stop.load() ? "stopped by signal" : "exiting");
    return 0;
}

// ---------------------------------------------------------------- CLI
WorkerOptions parse_worker_cli(int argc, char** argv, const std::string& module) {
    WorkerOptions o;
    o.module = module;
    std::string defaults;
    std::vector<std::string> configs, sets;
    auto need = [&](int& i) -> std::string {
        if (i + 1 >= argc) throw std::invalid_argument(std::string(argv[i]) + " needs a value");
        return argv[++i];
    };
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--db") o.db_path = need(i);
        else if (a == "--defaults") defaults = need(i);
        else if (a == "--config") configs.push_back(need(i));
        else if (a == "--set") sets.push_back(need(i));
        else if (a == "--owner") o.owner = need(i);
        else if (a == "--checkpoints") o.checkpoint_root = need(i);
        else if (a == "--poll") o.poll_s = std::stoi(need(i));
        else if (a == "--heartbeat") o.heartbeat_s = std::stoi(need(i));
        else if (a == "--lease") o.policy.lease_s = std::stoi(need(i));
        else if (a == "--max-rounds") o.policy.max_rounds = std::stoi(need(i));
        else if (a == "--max-attempts") o.policy.max_attempts = std::stoi(need(i));
        else if (a == "--once") o.once = true;
        else if (a == "--max-jobs") o.max_jobs = std::stoi(need(i));
        else if (a == "--min-free-gb") o.min_free_bytes = static_cast<std::uint64_t>(std::stod(need(i)) * (1ULL << 30));
        else throw std::invalid_argument("unknown option " + a);
    }
    if (o.db_path.empty()) throw std::invalid_argument("--db is required");
    if (o.owner.empty()) {
        const char* n = std::getenv("VOA_WORKER_NAME");
        char host[256] = {};
        gethostname(host, sizeof host - 1);
        o.owner = n && *n ? n : std::string(host) + "-" + std::to_string(getpid());
    }
    if (o.checkpoint_root.empty())
        o.checkpoint_root = (std::filesystem::path(o.db_path).parent_path() / "checkpoints").string();
    if (o.policy.lease_s < 10 * o.heartbeat_s)
        throw std::invalid_argument("--lease must be at least 10 x --heartbeat (fencing margin)");
    o.config = defaults.empty() ? json::object() : load_yaml_file(defaults);
    for (const auto& c : configs) deep_merge(o.config, load_yaml_file(c));
    for (const auto& s : sets) apply_set(o.config, s);
    o.config_hash = config_hash(o.config);
    return o;
}

}  // namespace voa::engine
