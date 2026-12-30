// voa-sleep: the engine's test module. A job "works" for `seconds` seconds in steps,
// checkpointing its progress after every step; it resumes from its checkpoint, yields when its budget
// or a stop request says so, can crash (crash_after) or blow its memory cap (mem_mb), and on completion
// writes one row into `result` (method 'rh', algo_version 0, params_hash 'voa-sleep'): the UNIQUE key
// (target, method, algo_version) makes a double completion fail loudly.
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "engine/worker.hpp"

using namespace voa::engine;

namespace {

JobReturn sleep_job(JobContext& ctx) {
    const auto& p = ctx.params();
    const long total = p.value("seconds", 20L), step = std::max(1L, p.value("step", 1L));
    const long crash_after = p.value("crash_after", 0L), mem_mb = p.value("mem_mb", 0L);
    long done = 0;
    if (const auto ck = ctx.load_checkpoint()) done = std::stol(*ck);
    std::vector<char> ballast;
    if (mem_mb > 0) {
        ballast.resize(static_cast<size_t>(mem_mb) << 20);
        for (size_t i = 0; i < ballast.size(); i += 4096) ballast[i] = 1;  // really touch the pages
    }
    long worked_here = 0;
    while (done < total) {
        if (ctx.should_yield()) {
            ctx.save_checkpoint(std::to_string(done));
            return {Outcome::yield, ""};
        }
        std::this_thread::sleep_for(std::chrono::seconds(step));
        done += step;
        worked_here += step;
        ctx.save_checkpoint(std::to_string(done));
        if (crash_after > 0 && worked_here >= crash_after) std::abort();
    }
    const auto target = ctx.lease().target_id;
    ctx.set_final_results([target](Db& db) {
        Stmt s(db, "INSERT INTO result (target_id, method, algo_version, complete, params_hash, finished_at) "
                   "VALUES (?1, 'rh', 0, 1, 'voa-sleep', ?2)");
        s.bind(1, target).bind(2, unix_now());
        s.run();
    });
    return {Outcome::done, ""};
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const WorkerOptions o = parse_worker_cli(argc, argv, "sleep");
        return run_queue_worker(o, sleep_job);
    } catch (const std::exception& e) {
        std::cerr << "voa-sleep: " << e.what() << "\n";
        return 2;
    }
}
