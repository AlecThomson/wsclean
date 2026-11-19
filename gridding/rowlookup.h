#ifndef WSCLEAN_GRIDDING_ROW_LOOKUP_H_
#define WSCLEAN_GRIDDING_ROW_LOOKUP_H_

#include <algorithm>
#include <bit>
#include <cstddef>
#include <span>
#include <vector>

namespace wsclean {

/**
 * Finds the row of a visibility in irregular data, in which every row
 * has its own number of channels and the visibilities of the rows are stored
 * one after the other. It only depends on the rows, so that it can be made
 * once and be used for all facets.
 */
class RowLookup {
 public:
  RowLookup() = default;

  /**
   * @param n_channels_per_band Number of channels of every data descriptor,
   * indexed by data descriptor id.
   */
  RowLookup(std::span<const size_t> data_desc_ids, std::span<const size_t> n_channels_per_band)
      : offsets_(data_desc_ids.size() + 1, 0) {
    const size_t n_rows = data_desc_ids.size();
    for (size_t row = 0; row != n_rows; ++row) {
      offsets_[row + 1] = offsets_[row] + n_channels_per_band[data_desc_ids[row]];
    }
    // The gridder asks for the row of every single visibility. Searching the
    // row offsets each time is too slow. The visibilities are therefore
    // divided into blocks of equal size, and a table holds the row of the
    // first visibility of every block. The row of a visibility is then the
    // row of its block or one of the few rows after it.
    //
    // The block size is the power of two 2^block_size_exponent_. The block of a
    // visibility can then be found with a bit shift instead of a division,
    // because index >> block_size_exponent_ equals index / 2^block_size_exponent_.
    // The block size is the largest power of two that does not exceed the mean
    // number of channels per row.
    // This makes the table about as large as the row offsets, while a block
    // holds only a few rows.
    const size_t n_visibilities = offsets_[n_rows];
    const size_t mean_channels = std::max<size_t>(n_visibilities / std::max<size_t>(n_rows, 1), 1);
    // The bit width of a value is one more than its base two logarithm,
    // rounded down.
    block_size_exponent_ = std::bit_width(mean_channels) - 1;
    const size_t block_size = size_t{1} << block_size_exponent_;
    const size_t n_blocks = n_visibilities / block_size + 1;
    block_rows_.assign(n_blocks, 0);
    size_t row = 0;
    for (size_t block = 0; block != n_blocks; ++block) {
      const size_t first_visibility = block * block_size;
      while (row + 1 < n_rows && offsets_[row + 1] <= first_visibility) {
        ++row;
      }
      block_rows_[block] = row;
    }
  }

  /**
   * Returns the row that holds the visibility with this index. This is called
   * for every visibility while gridding, and therefore has to be cheap.
   */
  size_t FindRow(size_t visibility_index) const {
    // Shifting the index gives the block of the visibility, see the
    // constructor. The table gives the row of the first visibility of that
    // block, and the row of this visibility is that row or one of the few
    // rows after it.
    const size_t block = visibility_index >> block_size_exponent_;
    size_t row = block_rows_[block];
    while (offsets_[row + 1] <= visibility_index) {
      ++row;
    }
    return row;
  }

  /// The index of the first visibility of the row.
  size_t RowOffset(size_t row) const { return offsets_[row]; }

  size_t NRows() const { return offsets_.size() - 1; }
  size_t NVisibilities() const { return offsets_.back(); }

 private:
  /**
   * The index of the first visibility of every row, with the total number of
   * visibilities as an extra last value. Without rows it therefore holds a
   * single zero.
   */
  std::vector<size_t> offsets_ = {0};
  /**
   * Speeds up finding the row of a visibility. The visibilities are divided
   * into blocks of 2^block_size_exponent_ visibilities, and value i is the row
   * that holds the first visibility of block i. See @ref FindRow().
   */
  std::vector<size_t> block_rows_ = {0};
  /// Each block of @ref block_rows_ holds 2^block_size_exponent_ visibilities.
  size_t block_size_exponent_ = 0;
};

}  // namespace wsclean

#endif  // WSCLEAN_GRIDDING_ROW_LOOKUP_H_
