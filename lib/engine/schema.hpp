#pragma once
// Creating databases from the embedded schema/*.sql (doc/db-schema.md).
#include <string>
#include <string_view>

#include "engine/sqlite.hpp"

namespace voa::engine {

// The DDL of a database kind: "rcft", "bootstrap_data", "archive", "catalogue", "candidates" (throws otherwise).
std::string_view schema_sql(const std::string& kind);
// Applies the schema to an empty database; refuses a database that already has another kind/version.
void init_database(Db& db, const std::string& kind);

}  // namespace voa::engine
