// SPDX-License-Identifier: GPL-3.0-or-later
#include "core/par.hpp"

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

void set_partition_file(const std::string& path) { partition() = path; }
const std::string& partition_file() { return partition(); }

}  // namespace cppmpas::par
