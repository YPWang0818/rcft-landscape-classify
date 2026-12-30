#include "engine/config.hpp"

#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "core/sha256.hpp"

#define RYML_SINGLE_HDR_DEFINE_NOW
#include "ryml/ryml_all.hpp"

namespace voa::engine {

namespace {

json scalar(const std::string& s, bool quoted) {
    if (quoted) return s;
    if (s.empty() || s == "~" || s == "null" || s == "Null" || s == "NULL") return nullptr;
    if (s == "true" || s == "True") return true;
    if (s == "false" || s == "False") return false;
    static const std::regex integer(R"(^[-+]?[0-9]+$)");
    if (std::regex_match(s, integer) && s.size() < 19) return std::stoll(s);
    return s;
}

json convert(ryml::ConstNodeRef n) {
    if (n.is_map()) {
        json o = json::object();
        for (ryml::ConstNodeRef ch : n.children()) {
            const auto k = ch.key();
            o[std::string(k.str, k.len)] = convert(ch);
        }
        return o;
    }
    if (n.is_seq()) {
        json a = json::array();
        for (ryml::ConstNodeRef ch : n.children()) a.push_back(convert(ch));
        return a;
    }
    if (n.has_val()) {
        const auto v = n.val();
        return scalar(std::string(v.str, v.len), n.is_val_quoted());
    }
    return nullptr;
}

}  // namespace

json yaml_to_json(const std::string& yaml_text) {
    ryml::Tree t = ryml::parse_in_arena(ryml::to_csubstr(yaml_text));
    if (t.empty()) return json::object();
    return convert(t.crootref());
}

json load_yaml_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read config " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    return yaml_to_json(ss.str());
}

void deep_merge(json& base, const json& over) {
    if (base.is_object() && over.is_object()) {
        for (auto it = over.begin(); it != over.end(); ++it) {
            if (base.contains(it.key()))
                deep_merge(base[it.key()], it.value());
            else
                base[it.key()] = it.value();
        }
        return;
    }
    base = over;
}

void apply_set(json& cfg, const std::string& assignment) {
    const auto eq = assignment.find('=');
    if (eq == std::string::npos || eq == 0) throw std::invalid_argument("--set expects key.path=value, got '" + assignment + "'");
    const std::string path = assignment.substr(0, eq), text = assignment.substr(eq + 1);
    json value;
    if (!text.empty() && (text[0] == '[' || text[0] == '{' || text[0] == '"'))
        value = json::parse(text);
    else
        value = scalar(text, false);
    json* node = &cfg;
    std::stringstream ss(path);
    std::string part;
    std::vector<std::string> parts;
    while (std::getline(ss, part, '.')) parts.push_back(part);
    for (size_t i = 0; i + 1 < parts.size(); ++i) {
        if (!node->is_object()) *node = json::object();
        node = &(*node)[parts[i]];
    }
    if (!node->is_object()) *node = json::object();
    (*node)[parts.back()] = value;
}

std::string config_hash(const json& cfg) { return voa::core::sha256_hex(cfg.dump()); }

}  // namespace voa::engine
