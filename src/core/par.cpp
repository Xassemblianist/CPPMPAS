// SPDX-License-Identifier: GPL-3.0-or-later
#include "core/par.hpp"

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <vector>

#include "core/error.hpp"

namespace cppmpas::par {

namespace {
std::unique_ptr<Comm>& slot() {
  static std::unique_ptr<Comm> c = std::make_unique<Comm>();
  return c;
}
std::string& partition() {
  static std::string p;
  return p;
}
}  // namespace

void Comm::exchange(const std::vector<std::vector<double>>& send, std::vector<std::vector<double>>& recv) {
  // one rank: nothing to send (a halo exchange on one rank has no peers)
  for (const auto& s : send)
    if (!s.empty()) throw Error("par::exchange: a one-rank run has no peer to send to");
  for (const auto& r : recv)
    if (!r.empty()) throw Error("par::exchange: a one-rank run has no peer to receive from");
}

void Comm::gather_bytes(const std::vector<char>& mine, std::vector<std::vector<char>>& out) { out.assign(1, mine); }

Comm& comm() { return *slot(); }
void set_comm(std::unique_ptr<Comm> c) {
  if (!c) throw Error("par::set_comm: no communicator");
  slot() = std::move(c);
}

namespace {
// FNV-1a over the bytes
void fnv(std::uint64_t& h, const char* p, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    h ^= static_cast<unsigned char>(p[i]);
    h *= 0x100000001b3ULL;
  }
}
// a file as its kind, its contents and its length (the length framing keeps file and name boundaries apart)
void fnv_file(std::uint64_t& h, const std::filesystem::path& p) {
  std::ifstream f(p, std::ios::binary);
  if (!f) {
    fnv(h, "U", 1);  // unreadable
    return;
  }
  fnv(h, "F", 1);
  std::vector<char> buf(1 << 20);
  std::uint64_t len = 0;
  while (f) {
    f.read(buf.data(), std::streamsize(buf.size()));
    fnv(h, buf.data(), std::size_t(f.gcount()));
    len += std::uint64_t(f.gcount());
  }
  fnv(h, reinterpret_cast<const char*>(&len), sizeof len);
}
}  // namespace

void check_same_on_ranks(const std::string& path, const std::string& what) {
  if (size() == 1) return;
  namespace fs = std::filesystem;
  std::uint64_t h = 0xcbf29ce484222325ULL;
  std::error_code ec;
  if (fs::is_directory(path, ec)) {
    fnv(h, "D", 1);
    std::vector<std::string> names;
    for (const auto& e : fs::directory_iterator(path, ec))
      if (e.is_regular_file(ec)) names.push_back(e.path().filename().string());
    std::sort(names.begin(), names.end());
    for (const auto& n : names) {
      fnv(h, n.c_str(), n.size() + 1);
      fnv_file(h, fs::path(path) / n);
    }
  } else if (fs::is_regular_file(path, ec)) {
    fnv_file(h, path);
  } else {
    fnv(h, "M", 1);  // missing
  }
  // the 64 bits in four 16-bit pieces, each the same on every rank when its minimum is its maximum
  bool same = true;
  for (int i = 0; i < 4; ++i) {
    const int v = static_cast<int>((h >> (16 * i)) & 0xffff);
    if (comm().min_int(v) != comm().max_int(v)) same = false;
  }
  if (!same)
    throw Error(what + " is missing on some ranks or differs between them: MPAS reads it on rank 0 and gives every "
                "rank its contents; a node-local input that differs has no verified port");
}

void set_partition_file(const std::string& path) { partition() = path; }
const std::string& partition_file() { return partition(); }

}  // namespace cppmpas::par
