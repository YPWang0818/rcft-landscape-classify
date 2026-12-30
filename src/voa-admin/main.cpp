// voa-admin: the administration CLI of the engine. `voa-admin help` lists the subcommands; each source file
// src/voa-admin/<command>.cpp documents its options.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>

#include "charlib/naming.hpp"
#include "core/version.hpp"

int mtc_check(int argc, char** argv);
int mtc_normalise(int argc, char** argv);
int db_command(int argc, char** argv);
int charlib_command(int argc, char** argv);
int catalogue_command(int argc, char** argv);
int blocks_command(int argc, char** argv);
int vvmf_command(int argc, char** argv);
int rh_command(int argc, char** argv);
int polar_command(int argc, char** argv);
int mlde_command(int argc, char** argv);
int exclude_command(int argc, char** argv);
int ident_command(int argc, char** argv);
int rcft_command(int argc, char** argv);

namespace {

void usage(std::FILE* out) {
    std::fprintf(out,
                 "usage: voa-admin <command> [options]\n"
                 "  --version            print the build version and mode\n"
                 "  mtc check [opts]     validate Anyon Atlas records (JSON lines on stdin)\n"
                 "  mtc normalise        canonical exact records (JSON lines on stdin and stdout)\n"
                 "  db init|status|snapshot|seed-test   database administration (see src/voa-admin/db.cpp)\n"
                 "  charlib build|kinds|coverage        the exact character engine (src/voa-admin/charlib.cpp)\n"
                 "  catalogue build      build catalogue.db (src/voa-admin/catalogue.cpp)\n"
                 "  vvmf fundamental|weight2            exact VVMFs of a datum (src/voa-admin/vvmf.cpp)\n"
                 "  rh run --c C         the RH bootstrap of one datum (development driver)\n"
                 "  polar run --c C      the polar-SDP search of one datum (development driver)\n"
                 "  mlde vectors|extend  Xi P against the MLDE; stored tables extended (src/voa-admin/mlde.cpp)\n"
                 "  exclude vectors|second-moment  the exclusion tests (src/voa-admin/exclude.cpp)\n"
                 "  ident vectors|tables  constructions with the characters of a vector (src/voa-admin/ident.cpp)\n"
                 "  rcft import-mtc|check  rcft.db: the Atlas import and the merge plan of a snapshot (src/voa-admin/rcft.cpp)\n"
                 "  blocks init|glue|identify|put-set|exclude|list|dump|contains ...  candidate sets in blocks (src/voa-admin/blocks.cpp)\n"
                 "  help                 this text\n");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        usage(stderr);
        return 2;
    }
    const char* cmd = argv[1];
    if (std::strcmp(cmd, "--version") == 0) {
        std::printf("voa-admin %.*s (%.*s)\n", static_cast<int>(voa::core::version().size()),
                    voa::core::version().data(), static_cast<int>(voa::core::build_mode().size()),
                    voa::core::build_mode().data());
        return 0;
    }
    if (std::strcmp(cmd, "help") == 0 || std::strcmp(cmd, "--help") == 0) {
        usage(stdout);
        return 0;
    }
    // VOA_IDENTITIES=FILE: the identity table of this call (lib/charlib/naming.hpp), to try an identity before it is
    // recorded in data/voa/identities.json. Said on stderr: it changes which constructions count as one VOA.
    if (const char* f = std::getenv("VOA_IDENTITIES"); f && *f) {
        std::ifstream in(f);
        if (!in) {
            std::fprintf(stderr, "voa-admin: cannot read VOA_IDENTITIES=%s\n", f);
            return 2;
        }
        try {
            voa::charlib::set_identities(voa::charlib::json::parse(in));
        } catch (const std::exception& e) {
            std::fprintf(stderr, "voa-admin: VOA_IDENTITIES=%s: %s\n", f, e.what());
            return 2;
        }
        std::fprintf(stderr, "voa-admin: the identity table is %s, not the built-in one\n", f);
    }
    if (std::strcmp(cmd, "mtc") == 0 && argc >= 3 && std::strcmp(argv[2], "check") == 0)
        return mtc_check(argc - 3, argv + 3);
    if (std::strcmp(cmd, "mtc") == 0 && argc >= 3 && std::strcmp(argv[2], "normalise") == 0)
        return mtc_normalise(argc - 3, argv + 3);
    if (std::strcmp(cmd, "db") == 0) return db_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "charlib") == 0) return charlib_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "catalogue") == 0) return catalogue_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "blocks") == 0) return blocks_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "vvmf") == 0) return vvmf_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "rh") == 0) return rh_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "polar") == 0) return polar_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "mlde") == 0) return mlde_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "exclude") == 0) return exclude_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "ident") == 0) return ident_command(argc - 2, argv + 2);
    if (std::strcmp(cmd, "rcft") == 0) return rcft_command(argc - 2, argv + 2);
    std::fprintf(stderr, "voa-admin: unknown command '%s'\n", cmd);
    usage(stderr);
    return 2;
}
