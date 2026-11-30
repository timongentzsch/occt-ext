// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Included only in the separately linked, single-threaded benchmark profiler.
#pragma once

#include <array>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <string>

namespace profile
{
inline std::map<std::string, long long> elapsed;
inline unsigned calls = 0;

inline long long now()
{
  timespec time;
  if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &time) != 0)
    std::abort();
  return time.tv_sec * 1000000000LL + time.tv_nsec;
}

struct Scope
{
  static inline Scope* active = nullptr;
  Scope*               parent = active;
  const char*          stage;
  long long            start;
  long long            children = 0;

  explicit Scope(const char* theStage, bool root = false)
      : stage(theStage), start(parent || root ? now() : 0)
  {
    if (start)
      active = this;
  }

  ~Scope()
  {
    if (!start)
      return;
    const long long duration = now() - start;
    elapsed[stage] += duration - children;
    if (parent)
      parent->children += duration;
    active = parent;
  }
};

template <class F> auto timed(const char* stage, F run)
{
  Scope scope(stage);
  return run();
}

// Some inputs call the operation twice. Accumulate both calls in the same row.
template <class F> auto operation(F run)
{
  ++calls;
  Scope scope("dispatch", true);
  return run();
}

inline void report(const char* operation, const char* input, int iterations)
{
  if (!calls || calls % iterations || elapsed.count("dispatch") == 0)
    std::abort();
  long long total = 0;
  for (const auto& entry : elapsed)
    total += entry.second;
  constexpr const char* checks[] = {"input validity", "result validity", "self-interference", "clearance"};
  std::array<long long, 5> parts = {total};
  for (size_t i = 0; i < parts.size() - 1; ++i)
  {
    const auto stage = elapsed.find(checks[i]);
    if (stage != elapsed.end())
    {
      parts[i + 1] = stage->second;
      parts[0] -= stage->second;
    }
  }
  std::fprintf(stderr, "# Profile | %s | %s", operation, input);
  for (long long duration : parts)
    std::fprintf(stderr, " | %.6f", 100.0 * duration / total);
  std::fprintf(stderr, "\n# Exclusive ms");
  for (const auto& [name, duration] : elapsed)
    std::fprintf(stderr, " | %s=%.9f", name.c_str(), duration * 1.e-6 / iterations);
  std::fputc('\n', stderr);
  elapsed.clear();
  calls = 0;
}
} // namespace profile
