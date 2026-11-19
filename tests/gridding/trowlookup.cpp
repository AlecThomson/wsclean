#include <boost/test/unit_test.hpp>

#include <cstddef>
#include <vector>

#include "../../gridding/rowlookup.h"

namespace wsclean {

namespace {
void CheckAllVisibilities(const std::vector<size_t>& data_desc_ids,
                          const std::vector<size_t>& n_channels_per_band) {
  const RowLookup row_lookup(data_desc_ids, n_channels_per_band);
  BOOST_REQUIRE_EQUAL(row_lookup.NRows(), data_desc_ids.size());
  size_t index = 0;
  for (size_t row = 0; row != data_desc_ids.size(); ++row) {
    BOOST_CHECK_EQUAL(row_lookup.RowOffset(row), index);
    const size_t n_channels = n_channels_per_band[data_desc_ids[row]];
    for (size_t channel = 0; channel != n_channels; ++channel) {
      BOOST_CHECK_EQUAL(row_lookup.FindRow(index), row);
      ++index;
    }
  }
  BOOST_CHECK_EQUAL(row_lookup.NVisibilities(), index);
}
}  // namespace

BOOST_AUTO_TEST_SUITE(row_lookup)

BOOST_AUTO_TEST_CASE(empty) {
  const RowLookup default_lookup;
  BOOST_CHECK_EQUAL(default_lookup.NRows(), 0);
  BOOST_CHECK_EQUAL(default_lookup.NVisibilities(), 0);
  CheckAllVisibilities({}, {8, 4});
}

BOOST_AUTO_TEST_CASE(equal_rows) {
  CheckAllVisibilities({0, 0, 0}, {1});
  CheckAllVisibilities({0, 0, 0, 0, 0}, {8});
}

BOOST_AUTO_TEST_CASE(frequency_bda) {
  // Data descriptor 1 is not used.
  CheckAllVisibilities({0, 2, 3, 3, 0, 2, 3, 3, 3, 0}, {16, 0, 4, 1});
}

BOOST_AUTO_TEST_CASE(few_long_rows) {
  // Most rows are much shorter than the step of the table.
  std::vector<size_t> data_desc_ids(100, 1);
  data_desc_ids[0] = 0;
  data_desc_ids[60] = 0;
  CheckAllVisibilities(data_desc_ids, {1000, 1});
}

BOOST_AUTO_TEST_CASE(rows_without_channels) {
  CheckAllVisibilities({1, 0, 1, 1, 0, 0, 1}, {5, 0});
  CheckAllVisibilities({1, 1, 1}, {5, 0});
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
