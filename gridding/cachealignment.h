#ifndef WSCLEAN_GRIDDING_CACHE_ALIGNMENT_H_
#define WSCLEAN_GRIDDING_CACHE_ALIGNMENT_H_

#include <atomic>
#include <cstddef>
#include <mutex>
#include <new>

// GCC warns about using std::hardware_destructive_interference_size in a
// header, because its value may differ between code that is compiled with
// different flags. This header is not installed, and all of WSClean is
// compiled with the same flags, so that can not happen here.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Winterference-size"
#endif

namespace wsclean {

// Prevent false sharing between threads by isolating mutexes and atomics on their own cache lines.
//
// When multiple threads frequently update adjacent variables in an array, they compete for
// ownership of the same cache line (false sharing), causing severe performance degradation.
// Using `std::hardware_destructive_interference_size` ensures each variable is
// spaced according to the CPU's cache line size (typically 64 bytes).
//
// We use wrapper structs because `std::mutex` and `std::atomic` have
// internal alignment requirements that can conflict with direct `alignas` application.
// The wrapper allows the compiler to satisfy both the cache line alignment and the type's own
// alignment requirements through padding.
//
// Important: These types must be allocated using std::make_unique_for_overwrite<T[]>(size)
// rather than std::vector<T>. std::vector does not guarantee that over-aligned types
// (alignas > alignof(std::max_align_t)) will respect the requested alignment. The C++
// standard only requires vector to honor alignments up to the platform's maximum scalar
// alignment, which is typically 16 bytes. Using make_unique_for_overwrite ensures the
// allocator respects our cache line alignment (64+ bytes) and avoids default-initialization
// overhead for large arrays.
//
// These wrappers were introduced to resolve bottlenecks in Predict/Invert operations,
// resulting in a measured 2.46x speedup for Predict on four nodes running with a 189 GB
// simulation.
#if defined(__cpp_lib_hardware_interference_size) && __cpp_lib_hardware_interference_size >= 201603
inline constexpr size_t kInterferenceSize = std::hardware_destructive_interference_size;
#else
#warning std::hardware_destructive_interference_size not supported; guessing cache size.
inline constexpr size_t kInterferenceSize = 64;
#endif
struct alignas(kInterferenceSize) CacheAlignedAtomic {
  std::atomic<size_t> value{0};
};
struct alignas(kInterferenceSize) CacheAlignedMutex {
  std::mutex value;
};

}  // namespace wsclean

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

#endif
