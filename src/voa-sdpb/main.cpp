// voa-sdpb: the SDPB child process of the engine (doc/architecture.md).
//
//   voa-sdpb --precision BITS
//
// SDPB is process-global (one GMP/MPFR precision per process, MPI_COMM_WORLD, its own SIGTERM
// handler, exceptions thrown on single ranks), so the modules never link it: they talk to one
// persistent voa-sdpb per precision over a pipe and kill/respawn it when it hangs or dies.
//
// Protocol: newline-delimited JSON, one request per line on stdin, one response per line on the
// protocol channel (the original stdout). Every number is a decimal string printed losslessly at
// the process precision. Requests:
//   {"op":"hello"}                                   -> {"ok":true,"version":..,"precision":..}
//   {"op":"solve","id":ID,"pmp":{..},"options":{..}} -> {"ok":true,"id":ID,"solution":{..}}
//                                                     | {"ok":false,"id":ID,"error":"..."}
//   {"op":"quit"}                                    -> exits 0
// End of input also exits 0 (the parent went away). Field names of "pmp", "options" and
// "solution" are those of the vendored sdpb-python shim (shim/sdpb_wrapper.hxx).
//
// stdout of the process is redirected to stderr at start-up, so SDPB's own console output can
// never corrupt the protocol channel.
#include <unistd.h>

#include <chrono>
#include <thread>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iostream>
#include <string>

#include "nlohmann/json.hpp"
#include "shim/sdpb_wrapper.hxx"

using nlohmann::json;
namespace sp = sdpb_python;

namespace {

// ---------------------------------------------------------------- JSON <-> shim types
// A field that is missing or null is "not given" (sdpb-python's _to_spec writes None as null).
bool has(const json& j, const char* key) {
    auto it = j.find(key);
    return it != j.end() && !it->is_null();
}

std::string get_str(const json& j, const char* key, const std::string& dflt) {
    auto it = j.find(key);
    if (it == j.end()) return dflt;
    if (!it->is_string()) throw std::invalid_argument(std::string("field '") + key + "' must be a string");
    return it->get<std::string>();
}

std::vector<std::string> str_vec(const json& j) {
    std::vector<std::string> v;
    for (const auto& e : j) v.push_back(e.get<std::string>());
    return v;
}

sp::Damped_Rational_Spec damped_rational(const json& j) {
    sp::Damped_Rational_Spec d;
    d.constant = get_str(j, "constant", "1");
    d.base = get_str(j, "base", "1");
    if (has(j, "poles")) d.poles = str_vec(j.at("poles"));
    return d;
}

sp::Polynomial_Matrix_Spec polynomial_matrix(const json& j) {
    sp::Polynomial_Matrix_Spec m;
    m.dim = j.at("dim").get<size_t>();
    for (const auto& row : j.at("polynomials")) {
        std::vector<std::vector<std::vector<std::string>>> r;
        for (const auto& entry : row) {
            std::vector<std::vector<std::string>> polys;
            for (const auto& poly : entry) polys.push_back(str_vec(poly));
            r.push_back(std::move(polys));
        }
        m.polynomials.push_back(std::move(r));
    }
    if (has(j, "prefactor")) {
        m.has_prefactor = true;
        m.prefactor = damped_rational(j.at("prefactor"));
    }
    if (has(j, "reduced_prefactor")) {
        m.has_reduced_prefactor = true;
        m.reduced_prefactor = damped_rational(j.at("reduced_prefactor"));
    }
    if (has(j, "max_num_poles")) {
        m.has_max_num_poles = true;
        m.max_num_poles = j.at("max_num_poles").get<int64_t>();
    }
    if (has(j, "sample_points")) {
        m.has_sample_points = true;
        m.sample_points = str_vec(j.at("sample_points"));
    }
    if (has(j, "sample_scalings")) {
        m.has_sample_scalings = true;
        m.sample_scalings = str_vec(j.at("sample_scalings"));
    }
    if (has(j, "reduced_sample_scalings")) {
        m.has_reduced_sample_scalings = true;
        m.reduced_sample_scalings = str_vec(j.at("reduced_sample_scalings"));
    }
    if (has(j, "bilinear_basis")) {  // sdpb-python form: [even, odd]
        m.has_bilinear_basis = true;
        for (const auto& p : j.at("bilinear_basis").at(0)) m.bilinear_basis_even.push_back(str_vec(p));
        for (const auto& p : j.at("bilinear_basis").at(1)) m.bilinear_basis_odd.push_back(str_vec(p));
    } else if (has(j, "bilinear_basis_even") || has(j, "bilinear_basis_odd")) {
        m.has_bilinear_basis = true;
        for (const auto& p : j.value("bilinear_basis_even", json::array())) m.bilinear_basis_even.push_back(str_vec(p));
        for (const auto& p : j.value("bilinear_basis_odd", json::array())) m.bilinear_basis_odd.push_back(str_vec(p));
    }
    return m;
}

sp::PMP_Spec pmp_spec(const json& j) {
    sp::PMP_Spec p;
    p.objective = str_vec(j.at("objective"));
    if (has(j, "normalization")) {
        p.has_normalization = true;
        p.normalization = str_vec(j.at("normalization"));
    }
    for (const auto& m : j.at("matrices")) p.matrices.push_back(polynomial_matrix(m));
    return p;
}

// Options start from SDPB's own defaults; only the fields present in the request change.
sp::Solver_Options solver_options(const json& j, size_t precision) {
    sp::Solver_Options o = sp::default_solver_options();
    o.precision = precision;
    o.verbosity = 0;
    o.want_z = false;
    auto i64 = [&](const char* k, int64_t& f) { if (has(j, k)) f = j.at(k).get<int64_t>(); };
    auto u64 = [&](const char* k, size_t& f) { if (has(j, k)) f = j.at(k).get<size_t>(); };
    auto flag = [&](const char* k, bool& f) { if (has(j, k)) f = j.at(k).get<bool>(); };
    auto str = [&](const char* k, std::string& f) { if (has(j, k)) f = j.at(k).get<std::string>(); };
    i64("max_iterations", o.max_iterations);
    i64("max_runtime", o.max_runtime);
    u64("max_shared_memory_bytes", o.max_shared_memory_bytes);
    flag("find_primal_feasible", o.find_primal_feasible);
    flag("find_dual_feasible", o.find_dual_feasible);
    flag("detect_primal_feasible_jump", o.detect_primal_feasible_jump);
    flag("detect_dual_feasible_jump", o.detect_dual_feasible_jump);
    flag("fast_step_length", o.fast_step_length);
    flag("want_z", o.want_z);
    flag("want_x", o.want_x);
    str("duality_gap_threshold", o.duality_gap_threshold);
    str("primal_error_threshold", o.primal_error_threshold);
    str("dual_error_threshold", o.dual_error_threshold);
    str("initial_matrix_scale_primal", o.initial_matrix_scale_primal);
    str("initial_matrix_scale_dual", o.initial_matrix_scale_dual);
    str("feasible_centering_parameter", o.feasible_centering_parameter);
    str("infeasible_centering_parameter", o.infeasible_centering_parameter);
    str("step_length_reduction", o.step_length_reduction);
    str("max_complementarity", o.max_complementarity);
    str("min_primal_step", o.min_primal_step);
    str("min_dual_step", o.min_dual_step);
    str("checkpoint_in", o.checkpoint_in);
    if (has(j, "verbosity")) o.verbosity = j.at("verbosity").get<int>();
    // Checkpoints are the engine's business, never SDPB's: an empty checkpoint_in makes SDPB look in
    // the current directory, so point it at a directory that does not exist.
    if (o.checkpoint_in.empty()) o.checkpoint_in = "/nonexistent/voa-sdpb-no-checkpoint";
    o.checkpoint_out.clear();
    o.output_dir.clear();
    o.profile_path.clear();
    return o;
}

json solution_json(const sp::Solution_Data& s) {
    json j;
    j["terminate_reason"] = s.terminate_reason;
    j["primal_objective"] = s.primal_objective;
    j["dual_objective"] = s.dual_objective;
    j["duality_gap"] = s.duality_gap;
    j["primal_error"] = s.primal_error;
    j["dual_error"] = s.dual_error;
    j["y"] = s.y;
    if (s.has_z) j["z"] = s.z;
    if (!s.x.empty()) j["x"] = s.x;
    j["iterations"] = s.iterations;
    j["runtime_ms"] = s.runtime_ms;
    j["precision"] = s.precision;
    j["dims"] = s.dims;
    j["num_points"] = s.num_points;
    return j;
}

// ---------------------------------------------------------------- main loop
int run(size_t precision, std::FILE* proto) {
    auto reply = [&](const json& j) {
        const std::string line = j.dump() + "\n";
        if (std::fwrite(line.data(), 1, line.size(), proto) != line.size() || std::fflush(proto) != 0)
            std::exit(3);  // the parent closed the pipe
    };
    sp::set_precision(precision);
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        json req;
        try {
            req = json::parse(line);
        } catch (const std::exception& e) {
            reply({{"ok", false}, {"error", std::string("bad request: ") + e.what()}});
            continue;
        }
        const std::string op = req.value("op", "");
        const json id = req.value("id", json());
        if (op == "quit") return 0;
        if (op == "hello") {
            reply({{"ok", true}, {"version", sp::version()}, {"precision", sp::precision()},
                   {"requested_precision", precision}});
            continue;
        }
        if (op != "solve") {
            reply({{"ok", false}, {"id", id}, {"error", "unknown op '" + op + "'"}});
            continue;
        }
        // One rank: an SDPB exception (e.g. a failed Cholesky decomposition) leaves no other rank
        // waiting in a collective, so the process can report it and serve the next request.
        try {
            const sp::PMP_Spec spec = pmp_spec(req.at("pmp"));
            const sp::Solver_Options opts = solver_options(req.value("options", json::object()), precision);
            const sp::Solution_Data sol = sp::solve_pmp(spec, opts);
            reply({{"ok", true}, {"id", id}, {"solution", solution_json(sol)}});
        } catch (const std::exception& e) {
            reply({{"ok", false}, {"id", id}, {"error", e.what()}});
        }
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    size_t precision = 0;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--precision") == 0 && i + 1 < argc) {
            precision = std::strtoull(argv[++i], nullptr, 10);
        } else if (std::strcmp(argv[i], "--parent") == 0 && i + 1 < argc) {
            // die with the parent: a SIGKILLed worker must not leave a solve running. A watchdog thread polls the
            // parent (PR_SET_PDEATHSIG would follow the spawning THREAD, and clients start children from pool threads).
            const pid_t parent = static_cast<pid_t>(std::strtol(argv[++i], nullptr, 10));
            if (getppid() != parent) return 3;
            std::thread([parent] {
                for (;;) {
                    std::this_thread::sleep_for(std::chrono::seconds(1));
                    if (getppid() != parent) _exit(3);
                }
            }).detach();
        } else if (std::strcmp(argv[i], "--version") == 0) {
            std::printf("voa-sdpb (SDPB %s)\n", sp::version().c_str());
            return 0;
        } else {
            std::fprintf(stderr, "usage: voa-sdpb --precision BITS [--parent PID]\n");
            return 2;
        }
    }
    if (precision < 64) {
        std::fprintf(stderr, "voa-sdpb: --precision BITS (>= 64) is required\n");
        return 2;
    }
    // Keep the original stdout as the protocol channel; send everything else written to fd 1
    // (SDPB, Elemental, MPI) to stderr.
    const int proto_fd = dup(STDOUT_FILENO);
    if (proto_fd < 0 || dup2(STDERR_FILENO, STDOUT_FILENO) < 0) {
        std::perror("voa-sdpb: dup");
        return 2;
    }
    std::FILE* proto = fdopen(proto_fd, "w");
    if (proto == nullptr) {
        std::perror("voa-sdpb: fdopen");
        return 2;
    }
    try {
        const int rc = run(precision, proto);
        sp::finalize();
        return rc;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-sdpb: fatal: %s\n", e.what());
        return 1;
    }
}
