#ifndef WSCLEAN_SYSTEM_COMPAT_H_
#define WSCLEAN_SYSTEM_COMPAT_H_

// Workarounds for features that the oldest supported compilers lack. Each says what replaces it
// once that is no longer the case, after which it should be removed.

#include <cstdio>
#include <string>

namespace wsclean {

// Formats a value like std::ostream << value does by default (6 significant digits, scientific
// notation for large and small values), unlike std::to_string(), which uses fixed notation.
// TODO: replace by std::format() once GCC 13, the first GCC with <format> (C++20), is the oldest
// supported compiler; the GCC 12 builds don't have it yet.
inline std::string ToString(double value) {
  char buffer[32];
  std::snprintf(buffer, sizeof(buffer), "%g", value);
  return buffer;
}

}  // namespace wsclean

#endif
