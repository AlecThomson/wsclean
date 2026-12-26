#include <boost/test/unit_test.hpp>

#include "../../main/settings.h"

namespace wsclean {

namespace {
/// @return A minimal Settings object, which passes Validate().
Settings ValidSettings() {
  Settings settings;
  settings.trimmed_image_width = 42;
  settings.trimmed_image_height = 42;
  settings.pixel_scale_x = 0.0042;
  settings.pixel_scale_y = 0.0042;
  return settings;
}
}  // namespace

BOOST_AUTO_TEST_SUITE(settings)

BOOST_AUTO_TEST_CASE(get_feather_size_default) {
  Settings settings;
  settings.trimmed_image_width = 10000;
  settings.trimmed_image_height = 15625;
  BOOST_CHECK_EQUAL(settings.GetFeatherSize(),
                    125);  // 1% of sqrt(10000*15625)
}

BOOST_AUTO_TEST_CASE(get_feather_size_override) {
  Settings settings;
  settings.feather_size = 100;
  settings.trimmed_image_width = 5000;
  settings.trimmed_image_height = 7000;
  BOOST_CHECK_EQUAL(settings.GetFeatherSize(), 100);
}

BOOST_AUTO_TEST_CASE(validate_default_settings) {
  Settings settings = ValidSettings();
  BOOST_CHECK_NO_THROW(settings.Validate());
}

BOOST_AUTO_TEST_CASE(validate_correct_pa) {
  Settings settings = ValidSettings();
  settings.correct_pa = true;
  BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  settings.polarizations = {aocommon::Polarization::StokesQ, aocommon::Polarization::StokesU};
  BOOST_CHECK_NO_THROW(settings.Validate());
  settings.pol_ref_direction = {1.0, -1.0};
  BOOST_CHECK_NO_THROW(settings.Validate());
  settings.correct_pa = false;
  BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(validate_multiscale_fits_mask) {
  Settings settings = ValidSettings();
  settings.fits_scales_mask = "scale-mask.fits";
  BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  settings.algorithm_type = radler::AlgorithmType::kMultiscale;
  BOOST_CHECK_NO_THROW(settings.Validate());
  BOOST_CHECK_EQUAL(settings.GetRadlerSettings().multiscale.scale_mask_filename, "scale-mask.fits");
}

BOOST_AUTO_TEST_CASE(validate_mpi_settings) {
  {  // Basic test, with 1 MPI Node and 1 output channel.
    Settings settings = ValidSettings();
    settings.n_mpi_nodes = 1;
    settings.master_does_work = true;
    settings.channel_to_node.push_back(0);
    BOOST_CHECK_NO_THROW(settings.Validate());
  }

  {  // Test with 3 MPI nodes, inactive master and 2 output channels.
    Settings settings = ValidSettings();
    settings.channels_out = 2;
    settings.n_mpi_nodes = 3;
    settings.master_does_work = false;
    settings.channel_to_node.push_back(1);
    settings.channel_to_node.push_back(2);
    BOOST_CHECK_NO_THROW(settings.Validate());
  }

  {  // Test with inactive master and a single node.
    Settings settings = ValidSettings();
    settings.n_mpi_nodes = 1;
    settings.master_does_work = false;
    settings.channel_to_node.push_back(0);
    BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  }

  {
    Settings settings = ValidSettings();
    settings.n_mpi_nodes = 1;
    settings.master_does_work = true;
    settings.channel_to_node.push_back(42);  // Invalid node index.
    BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  }

  {
    Settings settings = ValidSettings();
    settings.n_mpi_nodes = 1;
    settings.master_does_work = true;
    settings.channel_to_node.clear();  // Invalid size: Too small.
    BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  }

  {
    Settings settings = ValidSettings();
    settings.n_mpi_nodes = 1;
    settings.master_does_work = true;
    settings.channel_to_node.push_back(0);  // Invalid size: Too big.
    settings.channel_to_node.push_back(0);
    BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
  }
}

BOOST_AUTO_TEST_CASE(invalid_mpi_message_size) {
  Settings settings = ValidSettings();
  settings.n_mpi_nodes = 1;  // Enables MPI, including message size check.
  settings.max_mpi_message_size = 42'000'000'000;
  BOOST_CHECK_THROW(settings.Validate(), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(get_provider_polarization) {
  Settings settings = ValidSettings();
  settings.polarizations = {aocommon::Polarization::StokesU, aocommon::Polarization::StokesU};
  settings.facet_region_filename = "somefile.reg";
  settings.apply_facet_beam = true;
  BOOST_CHECK(settings.GetProviderPolarization(aocommon::Polarization::StokesU) ==
              aocommon::Polarization::Instrumental);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
