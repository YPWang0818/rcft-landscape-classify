#include "engine/checkpoint.hpp"

#include <fcntl.h>
#include <sys/statvfs.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace voa::engine {

namespace fs = std::filesystem;

namespace {
void fsync_path(const fs::path& p, int flags) {
    const int fd = ::open(p.c_str(), flags);
    if (fd < 0) throw std::runtime_error("open " + p.string() + ": " + std::strerror(errno));
    const int rc = ::fsync(fd);
    ::close(fd);
    if (rc != 0) throw std::runtime_error("fsync " + p.string() + ": " + std::strerror(errno));
}

long index_of(const fs::path& p) {  // state.<n>.bin -> n
    const std::string s = p.filename().string();
    if (s.rfind("state.", 0) != 0 || s.size() < 11 || s.substr(s.size() - 4) != ".bin") return -1;
    try {
        return std::stol(s.substr(6, s.size() - 10));
    } catch (...) {
        return -1;
    }
}
}  // namespace

std::string CheckpointStore::write(const std::string& job_key, std::int64_t epoch, const std::string& bytes) const {
    const fs::path dir = fs::path(root_) / job_key / ("e" + std::to_string(epoch));
    fs::create_directories(dir);
    long next = 0;
    std::vector<fs::path> existing;
    for (const auto& e : fs::directory_iterator(dir)) {
        const long n = index_of(e.path());
        if (n >= 0) {
            existing.push_back(e.path());
            next = std::max(next, n + 1);
        }
    }
    const fs::path final_path = dir / ("state." + std::to_string(next) + ".bin");
    const fs::path tmp = dir / ("state." + std::to_string(next) + ".tmp");
    {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        out.flush();
        if (!out) throw std::runtime_error("write " + tmp.string() + " failed");
    }
    fsync_path(tmp, O_RDONLY);
    fs::rename(tmp, final_path);
    fsync_path(dir, O_RDONLY | O_DIRECTORY);
    // Keep the newest `keep_` states of this epoch (the new one included).
    existing.push_back(final_path);
    std::sort(existing.begin(), existing.end(), [](const fs::path& a, const fs::path& b) { return index_of(a) < index_of(b); });
    while (static_cast<int>(existing.size()) > keep_) {
        std::error_code ec;
        fs::remove(existing.front(), ec);
        existing.erase(existing.begin());
    }
    return final_path.string();
}

std::optional<std::string> CheckpointStore::read(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return std::nullopt;
    std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return s;
}

std::uint64_t CheckpointStore::free_bytes() const {
    fs::create_directories(root_);
    struct statvfs st {};
    if (statvfs(root_.c_str(), &st) != 0) return 0;
    return static_cast<std::uint64_t>(st.f_bavail) * st.f_frsize;
}

}  // namespace voa::engine
