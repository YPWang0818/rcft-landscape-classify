#include "engine/schema.hpp"

#include <stdexcept>

#include "schema_sql.hpp"

namespace voa::engine {

std::string_view schema_sql(const std::string& kind) {
    if (kind == "rcft") return voa::schema::rcft;
    if (kind == "bootstrap_data") return voa::schema::bootstrap_data;
    if (kind == "archive") return voa::schema::archive;
    if (kind == "catalogue") return voa::schema::catalogue;
    if (kind == "candidates") return voa::schema::candidates;
    throw std::invalid_argument("unknown database kind '" + kind + "'");
}

void init_database(Db& db, const std::string& kind) {
    const auto sql = schema_sql(kind);
    if (const auto v = db.meta("schema_version")) {
        const auto k = db.meta("kind");
        if (k && *k != kind) throw std::runtime_error(db.path() + " is a " + *k + " database, not " + kind);
        return;  // already initialised
    }
    db.exec(sql);
    Stmt s(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('kind', ?1)");
    s.bind(1, kind);
    s.run();
}

}  // namespace voa::engine
