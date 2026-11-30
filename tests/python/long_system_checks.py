import glob
import os
import shutil
import subprocess
import sys
from wsgiref import validate

import casacore.tables
import h5py
import numpy as np
import pytest
from astropy.io import fits
from utils import (
    assert_taql,
    basic_mwa_image_check,
    compare_cleaned_images_equivalence,
    compute_rms,
    require_everybeam,
    require_idg,
    require_mpi,
    validate_call,
    validate_failing_call,
)

# Append current directory to system path in order to import testconfig
sys.path.append(".")

# Import configuration variables as test configuration (tcf)
import config_vars as tcf

"""
Test script containing a collection of wsclean commands, tested on big MWA/SKA
measurement sets. Tests contained in this file can be invoked via various routes:

- execute "make longsystemcheck"  in your build directory
- execute "[python3 -m] pytest [OPTIONS] source/long_system_checks.py::TestLongSystem::<test_name.py>" in your build/tests/python directory
"""


def name(name: str):
    return os.path.join(tcf.RESULTS_DIR, name)


def check_image_pixel(position, expected_value, filename, margin=0.03):
    """
    Checks if a specified pixel in a fits file is within the margin (given in units of Jy)
    of the given expected value.
    """
    with fits.open(filename) as image:
        value = image[0].data[position]
    assert expected_value - margin < value < expected_value + margin


def make_h5parm(
    solution_file, mode, solint, msin=tcf.LOFAR_3C196_MS, ntimes=0
):
    """
    Perfoms a simple solve to make a hdf5 parm with the given mode (e.g. scalar, diagonal, fulljones).
    """
    if ntimes != 0:
        ntimes_str = f"msin.ntimes={ntimes}"
    else:
        ntimes_str = ""
    dp3_run = f"DP3 msin={msin} {ntimes_str} msout= steps=[ddecal] ddecal.sourcedb=testmodel.txt ddecal.h5parm={solution_file} ddecal.solveralgorithm=directioniterative ddecal.mode={mode} ddecal.maxiter=1 ddecal.solint={solint}"
    validate_call(dp3_run.split())


def check_preapplied_beam_parameters(ms_name):
    """
    Check if the beam keywords were added to a measurement set after applying the beam.
    This checks DP3, but is required for WSClean to function correctly.
    """
    with casacore.tables.table(ms_name) as bda_table:
        bda_data_col = bda_table.col("DATA")
        fields = bda_data_col.fieldnames()
        assert "LOFAR_APPLIED_BEAM_MODE" in fields
        assert "LOFAR_APPLIED_BEAM_DIR" in fields


def set_test_gains_in_solution_file(solution_file):
    with h5py.File(solution_file, "a") as table:
        solset = table["sol000"]
        # times, freq, ant, dir, pol
        n_directions = solset["amplitude000/val"].shape[3]
        for i in range(0, n_directions):
            if solset["amplitude000/val"].ndim == 5:
                solset["amplitude000/val"][:, :, :, i, :] = i + 2
                solset["phase000/val"][:, :, :, i, :] = 0
            else:
                solset["amplitude000/val"][:, :, :, i] = i + 2
                solset["phase000/val"][:, :, :, i] = 0
        solset["amplitude000/weight"][:] = 1
        solset["phase000/weight"][:] = 1


def make_table_without_fixed_shapes(source, path, n_rows):
    """
    Makes an empty table with the columns of the source table, in which the
    arrays have no fixed shape. This allows rows with a different number of
    channels.
    """
    description = source.getdesc()
    for column in source.colnames():
        description[column]["dataManagerType"] = "StandardStMan"
        description[column]["dataManagerGroup"] = "StandardStMan"
        if "shape" in description[column]:
            del description[column]["shape"]
            description[column]["option"] = 0
    return casacore.tables.table(path, description, nrow=n_rows)


def split_into_two_spectral_windows(input_ms, output_ms, n_first_channels):
    """
    Copies a measurement set with one spectral window to a set in which the
    first n_first_channels channels form one spectral window and the other
    channels form a second one. Every row is split into a row for each of
    the two spectral windows.
    """
    with casacore.tables.table(input_ms) as source:
        n_rows = source.nrows()
        n_channels = source.getcell("DATA", 0).shape[0]
        ranges = [(0, n_first_channels), (n_first_channels, n_channels)]
        ms = make_table_without_fixed_shapes(source, output_ms, 2 * n_rows)
        for column in source.colnames():
            if not source.iscelldefined(column, 0):
                continue
            values = source.getcol(column)
            for window, (start, end) in enumerate(ranges):
                if column == "DATA_DESC_ID":
                    window_values = np.full(n_rows, window)
                elif values.ndim == 3:
                    window_values = values[:, start:end, :]
                else:
                    window_values = values
                ms.putcol(column, window_values, window, n_rows, 2)
        ms.putkeyword("MS_VERSION", source.getkeyword("MS_VERSION"))
        for keyword, value in source.getkeywords().items():
            if not isinstance(value, str) or not value.startswith("Table: "):
                continue
            subtable_path = os.path.join(output_ms, keyword)
            with casacore.tables.table(value[len("Table: ") :]) as subtable:
                if keyword == "SPECTRAL_WINDOW":
                    windows = make_table_without_fixed_shapes(
                        subtable, subtable_path, 2
                    )
                    for column in subtable.colnames():
                        cell = subtable.getcell(column, 0)
                        for window, (start, end) in enumerate(ranges):
                            if column == "NUM_CHAN":
                                windows.putcell(column, window, end - start)
                            elif isinstance(cell, np.ndarray):
                                windows.putcell(
                                    column, window, cell[start:end]
                                )
                            else:
                                windows.putcell(column, window, cell)
                    windows.close()
                else:
                    subtable.copy(subtable_path, deep=True).close()
            ms.putkeyword(keyword, "Table: " + subtable_path)
        ms.close()
    with casacore.tables.table(
        os.path.join(output_ms, "DATA_DESCRIPTION"), readonly=False
    ) as data_descriptions:
        data_descriptions.addrows(1)
        data_descriptions.putcell("SPECTRAL_WINDOW_ID", 1, 1)
        for column in ["POLARIZATION_ID", "FLAG_ROW"]:
            data_descriptions.putcell(
                column, 1, data_descriptions.getcell(column, 0)
            )


def swap_spectral_windows(ms):
    """
    Swaps the data descriptors of a set with two spectral windows, so that the
    data descriptors are in descending frequency order.
    """
    with casacore.tables.table(ms, readonly=False) as rows:
        rows.putcol("DATA_DESC_ID", 1 - rows.getcol("DATA_DESC_ID"))
    with casacore.tables.table(
        os.path.join(ms, "DATA_DESCRIPTION"), readonly=False
    ) as data_descriptions:
        data_descriptions.putcol(
            "SPECTRAL_WINDOW_ID", np.array([1, 0], dtype=np.int32)
        )


def reverse_channel_frequencies(ms, window):
    """
    Reverses the channel frequencies of a spectral window, so that these are
    in descending order.
    """
    with casacore.tables.table(
        os.path.join(ms, "SPECTRAL_WINDOW"), readonly=False
    ) as windows:
        frequencies = windows.getcell("CHAN_FREQ", window)
        windows.putcell("CHAN_FREQ", window, frequencies[::-1].copy())


def make_lofar_model_file(merge_facets=False):
    model_3c196 = f"""\
Format = Name, Patch, Type, Ra, Dec, I, Q, U, V, SpectralIndex, LogarithmicSI, ReferenceFrequency='150.e6', MajorAxis, MinorAxis, Orientation
,A,POINT, 08:13:36.0, 48.13.03.000,
,B,POINT, 08:23:36.0, 48.13.03.000,
,C,POINT, 08:03:36.0, 48.13.03.000,
"""

    if not merge_facets:
        model_3c196 += f"""\
,D,POINT, 08:13:36.0, 49.45.00.000,
,E,POINT, 08:13:36.0, 47.15.00.000,
"""

    top_facet = "B" if merge_facets else "D"
    bottom_facet = "A" if merge_facets else "E"

    enable_polarized = not merge_facets
    if enable_polarized:
        model_3c196 += f"""\
3c196, A, POINT, 08:13:36.0, 48.13.03.000, 0, 1, 0, 0, [0.0], false, , , ,
left, B, POINT, 08:23:36.0, 48.13.03.000, 0, 0, 1, 0, [0.0], false, , , ,
right, C, POINT, 08:03:36.0, 48.13.03.000, 0, 0, 0, 1, [0.0], false, , , ,
top, {top_facet}, POINT, 08:13:36.0, 49.45.00.000, 1, 0, 0, 0, [0.0], false, , , ,
bottom, {bottom_facet}, POINT, 08:13:36.0, 47.15.00.000, 0, -1, 0, 0, [0.0], false, , , ,
"""
    else:
        model_3c196 += f"""\
3c196, A, POINT, 08:13:36.0, 48.13.03.000, 1, 0, 0, 0, [0.0], false, , , ,
left, B, POINT, 08:23:36.0, 48.13.03.000, 1, 0, 0, 0, [0.0], false, , , ,
right, C, POINT, 08:03:36.0, 48.13.03.000, 1, 0, 0, 0, [0.0], false, , , ,
top, {top_facet}, POINT, 08:13:36.0, 49.45.00.000, 1, 0, 0, 0, [0.0], false, , , ,
bottom, {bottom_facet}, POINT, 08:13:36.0, 47.15.00.000, 1, 0, 0, 0, [0.0], false, , , ,
"""

    with open("testmodel.txt", "w") as f:
        f.write(model_3c196)


def make_lofar_region_file(merge_facets=False):
    direction_names = (
        ["A", "B", "C", "B", "A"]
        if merge_facets
        else ["A", "B", "C", "D", "E"]
    )

    # Created using:
    # ds9_facet_generator.py --h5 out.h5 --ms LOFAR_3C196.ms/ --imsize 2500 --pixelscale 600 --outputfile 3c196-with-5-facets.reg
    # The h5 parm can be created with Dp3, e.g.:
    # DP3 msin=3c196-simulation.ms/ msout=test.ms msout.overwrite=True steps=[ddecal] ddecal.sourcedb=testmodel.txt ddecal.h5parm=out.h5 ddecal.solint=100 ddecal.mode=scalar ddecal.solveralgorithm=directioniterative
    facets_3c196 = f"""# Region file format: DS9 version 4.1
global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1
fk5

polygon(124.65026,47.72693,124.65027,48.97713,122.14973,48.97713,122.14974,47.72693) # text={direction_names[0]}
point(123.4,48.2175)
polygon(170.51499,-18.67893,242.70949,37.18997,245.26832,39.29522,124.65027,48.97713,124.65026,47.72693,156.25106,-22.65241) # text={direction_names[1]}
point(125.9,48.2175)
polygon(4.05193,37.22353,76.33129,-18.69386,90.54899,-22.65230,122.14974,47.72693,122.14973,48.97713,1.53191,39.29548) # text={direction_names[2]}
point(120.9,48.2175)
polygon(1.53191,39.29548,122.14973,48.97713,124.65027,48.97713,245.26832,39.29522) # text={direction_names[3]}
point(123.4,49.75)
polygon(156.25106,-22.65241,124.65026,47.72693,122.14974,47.72693,90.54899,-22.65230) # text={direction_names[4]}
point(123.4,47.25)
"""
    with open("3c196-with-5-facets.reg", "w") as f:
        f.write(facets_3c196)


@pytest.fixture
def mwa_model_file_fixture():
    model_mwa = """Format = Name, Patch, Type, Ra, Dec, I, Q, U, V, SpectralIndex, LogarithmicSI, ReferenceFrequency='150.e6', MajorAxis, MinorAxis, Orientation
,A,POINT, 10:45:38.660, -18.57.59.84,
,B,POINT, 09:39:55.525, -18.37.50.39,
,C,POINT, 10:45:40.373, -33.22.01.49,
,D,POINT, 09:37:54.141, -33.44.39.62,
topleft, A, POINT, 10:45:38.660, -18.57.59.84, 1, 0, 0, 0, [0.0], false, , , ,
topright, B, POINT, 09:39:55.525, -18.37.50.39, 1, 0, 0, 0, [0.0], false, , , ,
bottomleft, C, POINT, 10:45:40.373, -33.22.01.49, 1, 0, 0, 0, [0.0], false, , , ,
bottomright, D, POINT, 09:37:54.141, -33.44.39.62, 1, 0, 0, 0, [0.0], false, , , ,
"""
    with open("testmodel.txt", "w") as f:
        f.write(model_mwa)


@pytest.fixture
def mwa_region_file_fixture():
    # Because we phase shift the MWA set to zenith, we can't use
    # the already existing region file from tests/data.
    # Positions are in degrees (ra, dec)
    # top left = 162.1875000, -17.8200000
    # top right = 144.2041667, -17.7708333
    # bottom left = 163.6416667, -34.8338889
    # bottom right = 142.7583333, -34.8186111
    facets_mwa = """# Region file format: DS9 version 4.1
global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1
fk5

polygon(164,-17,164,-23,154,-23,154,-17)
polygon(154,-17,154,-23,142,-23,142,-17)
polygon(164,-23,164,-35,154,-37,154,-23)
polygon(154,-23,154,-37,142,-35,142,-23)
"""
    with open("mwa-with-4-facets.reg", "w") as f:
        f.write(facets_mwa)


# Dimensions are pol, freq, y, x
i_source_pos = (0, 0, 1802, 1250)
q_source_pos = (0, 0, 1250, 1250)
negative_q_source_pos = (0, 0, 902, 1250)
u_source_pos = (0, 0, 1260, 651)
v_source_pos = (0, 0, 1260, 1850)


@pytest.mark.usefixtures("prepare_large_ms")
class TestLongSystem:
    """
    Collection of long system tests.
    """

    def test_dirty_image(self):
        # Make dirty image
        s = f"{tcf.WSCLEAN} -name {name('test-dirty')} {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_clean_rectangular_unpadded_image(self):
        # Clean a rectangular unpadded image
        s = f"{tcf.WSCLEAN} -name {name('clean-rectangular')} -padding 1 -local-rms \
              -auto-threshold 5 -mgain 0.8 -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_automask_multiscale_clean(self):
        # Auto-masked multi-scale clean
        s = f"{tcf.WSCLEAN} -name {name('multiscale-automasked')} -auto-threshold 0.5 -auto-mask 3 \
              -mgain 0.8 -multiscale -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multiple_intervals(self):
        # Multiple intervals
        s = f"{tcf.WSCLEAN} -name {name('intervals')} -intervals-out 3 \
            {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multiple_intervals_with_sorting(self):
        # Multiple intervals
        taql_cmd = f"taql select from {tcf.MWA_MS} orderby DESC TIME giving reversed.ms"
        validate_call(taql_cmd.split())

        # The options -channel-range and -interval are added to make the imaging quick. One of the intervals options
        # is also necessary in order to require time-ordered measurement sets (without it, the first two cmds won't fail).
        base_parameters = (
            f"-channel-range 0 24 -name {name('intervals-with-sort-ms')} \
            -intervals-out 3 -interval 0 6 {tcf.DIMS_RECTANGULAR} reversed.ms"
        )
        s = f"{tcf.WSCLEAN} -reorder {base_parameters}"
        validate_failing_call(s.split())
        s = f"{tcf.WSCLEAN} -no-reorder {base_parameters}"
        validate_failing_call(s.split())

        s = f"{tcf.WSCLEAN} -sort-ms -reorder {base_parameters}"
        validate_call(s.split())
        s = f"{tcf.WSCLEAN} -sort-ms -no-reorder {base_parameters}"
        validate_call(s.split())

    def test_multiple_intervals_and_channels(self):
        # Multiple intervals + multiple channels with some cleaning
        s = f"{tcf.WSCLEAN} -name {name('intervals-and-channels')} -intervals-out 3 \
            -channels-out 2 -niter 1000 -mgain 0.8 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multiple_intervals_and_facets(self):
        # Multiple intervals + multiple facets with some cleaning
        s_base = f"{tcf.WSCLEAN} -name {name('intervals-and-facets')} -intervals-out 3 \
            -facet-regions {tcf.FACETFILE_4FACETS}"
        s = f"{s_base} -niter 1000 -mgain 0.8 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # Run predict, using the model generated above.
        s = f"{s_base} -predict {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_hogbom(self):
        # Multi-frequency Högbom clean, no parallel gridding
        s = f"{tcf.WSCLEAN} -name {name('mfhogbom')} -channels-out 4 -join-channels -auto-threshold 3 \
            -mgain 0.8 -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_without_joining_pol(self):
        # Multi-frequency clean, no joining of pols (reproduces bug #128)
        s = f"{tcf.WSCLEAN} -name {name('mf-no-join-pol')} -pol iv -channels-out 2 -join-channels -niter 1 -interval 10 13 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_hogbom_spectral_fit(self):
        # Multi-frequency Högbom clean with spectral fitting
        s = f"{tcf.WSCLEAN} -name {name('mfhogbom-fitted')} -channels-out 4 -join-channels -parallel-gridding 4 \
           -fit-spectral-pol 2 -auto-threshold 3 -mgain 0.8 \
               -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_multiscale_parallel_inmemory(self):
        # Multi-frequency multi-scale clean with spectral fitting, pallel gridding & cleaning.
        # The 'in-memory' MS provider is used for testing that feature.
        s = f"{tcf.WSCLEAN} -name {name('mfms-fitted')} -channels-out 4 -join-channels -parallel-gridding 4 \
             -parallel-deconvolution 1000 -fit-spectral-pol 2 -multiscale -auto-threshold 0.5 \
                  -auto-mask 3 -mgain 0.8 -niter 1000000 -in-memory -no-update-model-required {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_save_components(self):
        test_name = name("mfms-components")

        # Remove old component list if it exists
        component_file = test_name + "-sources.txt"
        if os.path.exists(component_file):
            os.remove(component_file)

        # Save the list of components
        s = f"{tcf.WSCLEAN} -name {test_name} -save-source-list -channels-out 4 \
            -join-channels -parallel-gridding 4 -fit-spectral-pol 2 \
                -auto-threshold 0.5 -auto-mask 3 -mgain 0.8 -niter 1000000 \
                    -multiscale -parallel-deconvolution 1000 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # Check whether source files is generated
        assert os.path.isfile(component_file)

    def test_save_components_joined_polarizations(self):
        # With joined polarizations, one source list is written per
        # polarization, all with the same components.
        test_name = name("joined-pol-components")
        pols = ["XX", "XY", "XYi", "YY"]
        component_files = [f"{test_name}-{pol}-sources.txt" for pol in pols]
        for component_file in component_files:
            if os.path.exists(component_file):
                os.remove(component_file)

        s = f"{tcf.WSCLEAN} -name {test_name} -save-source-list -gridder wstacking \
            -pol xx,xy,yx,yy -join-polarizations -channels-out 2 -join-channels \
                -fit-spectral-pol 2 -multiscale -auto-threshold 1 -mgain 0.8 \
                    -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

        component_names = []
        for component_file in component_files:
            assert os.path.isfile(component_file)
            with open(component_file) as f:
                component_names.append(
                    [line.split(",")[0] for line in f.readlines()[1:]]
                )
        assert len(component_names[0]) > 0
        for names in component_names[1:]:
            assert names == component_names[0]

    def test_stokes_without_joining_polarizations(self):
        s = f"{tcf.WSCLEAN} -name {name('stokes-data-without-joining')} -niter 1000 \
            -interval 5 15 -channel-range 0 24 -pol IQUV -mgain 0.85 -parallel-gridding 4 \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # If resetting of columns is going incorrectly, some of the polarizations may be zero.
        # This is checked by imaging the model column and checking the images.
        s = f"{tcf.WSCLEAN} -name {name('stokes-model-without-joining')} -gridder wstacking \
            -interval 5 15 -channel-range 0 24 -pol XX,XY,YX,YY -parallel-gridding 4 \
            -data-column MODEL_DATA -no-dirty \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        basic_mwa_image_check(
            name("stokes-model-without-joining-XX-image.fits")
        )
        basic_mwa_image_check(
            name("stokes-model-without-joining-XY-image.fits")
        )
        # Reminder: full linear pol imaging creates an "imaginary" XY image, not a YX image.
        basic_mwa_image_check(
            name("stokes-model-without-joining-XYi-image.fits")
        )
        basic_mwa_image_check(
            name("stokes-model-without-joining-YY-image.fits")
        )

    def test_linear_joined_polarizations(self):
        # Linear joined polarizations with 4 joined channels
        s = f"{tcf.WSCLEAN} -name {name('linearpol')} -niter 1000000 -auto-threshold 3.0 \
             -pol XX,YY,XY,YX -join-polarizations -join-channels -mgain 0.85 \
                 -channels-out 4 -parallel-gridding 16 -gridder wstacking {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        s = f"{tcf.WSCLEAN} -name {name('linearpol-model-column')} -gridder wstacking \
            -interval 5 15 -pol XX,XY,YX,YY -channels-out 4 -parallel-gridding 16 \
            -data-column MODEL_DATA -no-dirty -join-channels \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        for channel in range(0, 3):
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XX-image.fits")
            )
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XY-image.fits")
            )
            # Reminder: full linear pol imaging creates an "imaginary" XY image, not a YX image.
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XYi-image.fits")
            )
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-YY-image.fits")
            )

    def test_two_timesteps(self):
        # Image two timesteps
        s = f"{tcf.WSCLEAN} -name {name('two-timesteps')} -niter 1000000 -auto-threshold 3.0 \
            -intervals-out 2 -interval 20 22 -mgain 0.85 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_stop_on_negative_components(self):
        # Stop on negative components
        s = f"{tcf.WSCLEAN} -name {name('stop-on-negatives')} -stop-negative -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_save_imaging_weights(self):
        s = f"{tcf.WSCLEAN} -name {name('store-imaging-weights')} -no-reorder -store-imaging-weights {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    @pytest.mark.parametrize(
        "gridder, test_name",
        (["wstacking", "shift-ws"], ["wgridder", "shift-wg"]),
    )
    def test_shift_image(self, gridder, test_name):
        # Shift the image with w-stacking and w-gridder gridder
        s = f"{tcf.WSCLEAN} -gridder {gridder} -name {name(test_name)} -mgain 0.8 -auto-threshold 5 -niter 1000000 -make-psf {tcf.DIMS_RECTANGULAR} -shift 08h09m20s -39d06m54s -no-update-model-required {tcf.MWA_MS}"
        validate_call(s.split())

    def test_shifted_source_list(self):
        # Shift the image and check coordinates in source list
        s = f"{tcf.WSCLEAN} -name {name('shifted-source-list')} -niter 1 {tcf.DIMS_RECTANGULAR} -shift 08h09m20s -39d06m54s -save-source-list {tcf.MWA_MS}"
        validate_call(s.split())
        source_file = f"{name('shifted-source-list')}-sources.txt"
        assert os.path.isfile(source_file)
        with open(source_file) as f:
            lines = f.readlines()
            # There should be a header line and a single source line in the file
            assert len(lines) == 2
            # 3rd and 4th column contain ra and dec
            cols = lines[1].split(",")
            assert len(cols) >= 4
            ra_str = cols[2]
            dec_str = cols[3]
            assert ra_str[0:5] + " " + dec_str[0:6] == "07:49 -44.12"

    def test_missing_channels_in_deconvolution(self):
        # The test set has some missing MWA subbands. One MWA subband is 1/24 of the data (32/768 channels), so
        # by imaging with -channels-out 24, it is tested what happens when an output channel has no data.
        s = f"{tcf.WSCLEAN} -name {name('missing-channels-in-deconvolution')} -gridder wgridder {tcf.DIMS_LARGE} -baseline-averaging 2.0 -no-update-model-required -niter 150000 -auto-threshold 2.0 -auto-mask 5.0 -mgain 0.9 -channels-out 24 -join-channels -fit-spectral-pol 4 {tcf.MWA_MS}"
        validate_call(s.split())

    def test_grid_with_beam(self):
        require_idg()
        require_everybeam()

        name = "idg-beam"

        # Remove existing component files if present
        for source_file in ["sources", "sources-pb"]:
            component_file = name + "-" + source_file + ".txt"
            if os.path.exists(component_file):
                os.remove(component_file)

        s = f"{tcf.WSCLEAN} -name {name} -use-idg -grid-with-beam -save-source-list -mgain 0.8 -auto-threshold 5 -niter 1000000 -interval 10 14 {tcf.DIMS_LARGE} -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())
        for image_type in [
            "psf",
            "beam",
            "dirty",
            "image",
            "image-pb",
            "model",
            "model-pb",
            "residual",
            "residual-pb",
        ]:
            image_name = name + "-" + image_type + ".fits"
            assert os.path.isfile(image_name)
        # Check whether source files are generated
        for source_file in ["sources", "sources-pb"]:
            assert os.path.isfile(name + "-" + source_file + ".txt")

    def test_two_facets(self):
        # Apply the facet to the image
        s = f"{tcf.WSCLEAN} -name {name('two-facets')} -facet-regions {tcf.FACETFILE_2FACETS} \
            {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_nfacets_pol_xx_yy(self):
        # Request two polarizations on approximately 25 facets
        s = f"{tcf.WSCLEAN} -name {name('nfacets-XX_YY')} -pol XX,YY \
            -facet-regions {tcf.FACETFILE_NFACETS} {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    @pytest.mark.parametrize("npol", (2, 4))
    def test_facet_h5solution(self, npol):
        # Test facet-based imaging and applying h5 solutions
        # where the polarization axis in the h5 file has size npol
        h5download = (
            f"wget -N -q {tcf.WSCLEAN_DATA_URL}/mock_soltab_{npol}pol.h5"
        )
        validate_call(h5download.split())

        name = f"facet-h5-{npol}pol"
        s = f"{tcf.WSCLEAN} -gridder wgridder -name {name} -apply-facet-solutions mock_soltab_{npol}pol.h5 ampl000,phase000 -pol xx,yy -facet-regions {tcf.FACETFILE_4FACETS} {tcf.DIMS_LARGE} -join-polarizations -interval 10 14 -niter 1000000 -auto-threshold 5 -mgain 0.8 {tcf.MWA_MS}"
        validate_call(s.split())

        # Check for output images
        assert os.path.isfile(f"{name}-psf.fits")
        for pol in ["XX", "YY"]:
            trunk = name + "-" + pol
            for image_type in [
                "image",
                "image-pb",
                "dirty",
                "model",
                "model-pb",
                "residual",
                "residual-pb",
            ]:
                image_name = trunk + "-" + image_type + ".fits"
                assert os.path.isfile(image_name)

    def test_facet_beam(self):
        # Test facet beam, using 4 polarizations
        s = f"{tcf.WSCLEAN} -name {name('nfacets-iquv-facet-beam')} -interval 10 14 -apply-facet-beam -pol iquv -join-polarizations \
            -facet-regions {tcf.FACETFILE_NFACETS} {tcf.DIMS_RECTANGULAR} \
                -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())

    def test_mpi_join_channels(self):
        require_mpi()

        # Test wsclean-mp command
        s = f"{tcf.MPIRUN} {tcf.WSCLEAN_MP} -name {name('mpi-join')} {tcf.DIMS_RECTANGULAR} -channels-out 2 -join-channels -niter 1000000 -mgain 0.8 -auto-threshold 5 -multiscale -no-update-model-required {tcf.MWA_MS}"
        validate_call(s.split())

    def test_mpi_split_channels(self):
        require_mpi()

        s = f"{tcf.MPIRUN} {tcf.WSCLEAN_MP} -name {name('mpi-split')} {tcf.DIMS_RECTANGULAR} -channels-out 2 -niter 1000000 -mgain 0.8 -auto-threshold 5 -multiscale -no-update-model-required {tcf.MWA_MS}"
        validate_call(s.split())

    def test_idg_with_reuse_psf(self):
        # Test for issue #81: -reuse-psf gives segmentation fault in IDG
        require_idg()
        require_everybeam()
        # First make sure input files exist:
        s = f"{tcf.WSCLEAN} -name {name('idg-reuse-psf-A')} {tcf.DIMS_LARGE} -use-idg -idg-mode cpu -grid-with-beam -interval 10 14 -mgain 0.8 -niter 1 -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())
        # Model image A is copied to B-model-pb corrected image, to avoid
        # issues due to NaN values in the A-model-pb.fits file.
        # As such, this test is purely illlustrative.
        os.rename(
            name("idg-reuse-psf-A") + "-model.fits",
            name("idg-reuse-psf-B") + "-model-pb.fits",
        )
        os.rename(
            name("idg-reuse-psf-A") + "-beam.fits",
            name("idg-reuse-psf-B") + "-beam.fits",
        )
        # Now continue:
        s = f"{tcf.WSCLEAN} -name {name('idg-reuse-psf-B')} {tcf.DIMS_LARGE} -use-idg -idg-mode cpu -grid-with-beam -interval 10 14 -mgain 0.8 -niter 1 -continue -reuse-psf {name('idg-reuse-psf-A')} -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())

    @pytest.mark.skip(
        reason="-reuse-dirty and -grid-with-beam options conflict due to average beam computation (AST-995)"
    )
    def test_idg_with_reuse_dirty(self):
        # Test for issue #80: -reuse-dirty option fails (#80)
        require_idg()
        require_everybeam()
        # First make sure input files exist:
        s = f"{tcf.WSCLEAN} -name {name('idg-reuse-dirty-A')} {tcf.DIMS_LARGE} -use-idg -idg-mode cpu -grid-with-beam -interval 10 14 -mgain 0.8 -niter 1 -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())
        # Model image A is copied to B-model-pb corrected image, to avoid
        # issues due to NaN values in the A-model-pb.fits file.
        # As such, this test is purely illlustrative.
        os.rename(
            name("idg-reuse-dirty-A") + "-model.fits",
            name("idg-reuse-dirty-B") + "-model-pb.fits",
        )
        # Now continue:
        s = f"{tcf.WSCLEAN} -name {name('idg-reuse-dirty-B')} {tcf.DIMS_LARGE} -use-idg -idg-mode cpu -grid-with-beam -interval 10 14 -mgain 0.8 -niter 1 -continue -reuse-dirty {name('idg-reuse-dirty-A')} -mwa-path . {tcf.MWA_MS}"
        validate_call(s.split())

    def test_masked_parallel_deconvolution(self):
        # Test for two issues:
        # - issue #96: Source edges in restored image after parallel deconvolution
        # - issue #31: Model images are masked in parallel cleaning
        # The result of this test should be a model image with an unmasked Gaussian and a
        # properly residual. Before the fix, the Gaussian was masked in the model, and
        # therefore only a single pixel was visible, and residual would only be updated
        # on the place of the pixel.

        # First create a mask image with one pixel set:
        s = f"{tcf.WSCLEAN} -name {name('masked-parallel-deconvolution-prepare')} -size 256 256 -scale 1amin -interval 10 14 -niter 1 {tcf.MWA_MS}"
        validate_call(s.split())
        # Now use this as a mask, and force a Gaussian on the position
        s = f"{tcf.WSCLEAN} -name {name('masked-parallel-deconvolution')} -size 256 256 -scale 1amin -fits-mask {name('masked-parallel-deconvolution-prepare')}-model.fits -interval 10 14 -niter 10 -parallel-deconvolution 128 -multiscale -multiscale-scales 10 {tcf.MWA_MS}"
        validate_call(s.split())
        for f in glob.glob(
            f"{name('masked-parallel-deconvolution-prepare')}*.fits"
        ):
            os.remove(f)

    @pytest.mark.parametrize("use_beam", (False, True))
    def test_idg_predict(self, use_beam):
        require_idg()
        if use_beam:
            require_everybeam()
        # Check whether primary beam corrected image is used in -predict
        # First make sure model images exist
        run_name = name("idg-predict")
        grid_with_beam = "-grid-with-beam" if use_beam else ""
        s0 = f"{tcf.WSCLEAN} -name {run_name} {tcf.DIMS_LARGE} -use-idg -idg-mode cpu {grid_with_beam} -interval 10 12 -mgain 0.8 -niter 1 -mwa-path . {tcf.MWA_MS}"
        validate_call(s0.split())

        # Remove the model image that shouldn't be needed for the predict
        if use_beam:
            # Move model.fits to model-pb.fits file. Formally, the model-pb.fits file
            # should be used directly, but as this file can contain NaN values, a predict run
            # can bail out on these NaN values.
            os.rename(f"{run_name}-model.fits", f"{run_name}-model-pb.fits")

        s1 = f"{tcf.WSCLEAN} -name {run_name} {tcf.DIMS_LARGE} -predict -use-idg -idg-mode cpu {grid_with_beam} -interval 10 12 -mwa-path . {tcf.MWA_MS}"
        validate_call(s1.split())

    def test_catch_invalid_channel_selection(self):
        # Invalid selection: people often forget the second value of -channel-range is an open interval end (i.e. excluded the value itself).
        s = f"{tcf.WSCLEAN} -name {name('test-caught-bad-selection')} -channels-out 256 -channel-range 0 255 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        with pytest.raises(Exception):
            validate_call(s.split())

    def test_catch_invalid_channel_selection_with_gaps(self):
        s = f"{tcf.WSCLEAN} -name {name('test-caught-bad-selection')} -gap-channel-division -channels-out 256 -channel-range 0 255 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        with pytest.raises(Exception):
            validate_call(s.split())

    def test_catch_invalid_channel_selection_with_division(self):
        s = f"{tcf.WSCLEAN} -name {name('test-caught-bad-selection')} -channel-division-frequencies 145e6 -channels-out 256 -channel-range 0 255 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        with pytest.raises(Exception):
            validate_call(s.split())

    def test_multiband_no_mf_weighting(self):
        # Tests issue #105: Segmentation fault (core dumped), when grouping spectral windows + no-mf-weighting Master Branch
        # The issue was caused by invalid indexing into the BandData object.
        s = f"{tcf.WSCLEAN} -name {name('vla-multiband-no-mf')} -size 768 768 -scale 0.05arcsec -pol QU -mgain 0.85 -niter 1000 -auto-threshold 3 -join-polarizations -squared-channel-joining -no-update-model-required -no-mf-weighting {tcf.JVLA_MS}"
        validate_call(s.split())
        for f in glob.glob(f"{name('vla-multiband-no-mf')}*.fits"):
            os.remove(f)

    def test_spectrally_fitted_with_joined_polarizations(self):
        s = f"{tcf.WSCLEAN} -name {name('iv-jointly-fitted')} {tcf.DIMS_LARGE} -parallel-gridding 4 -channels-out 4 -join-channels -fit-spectral-pol 2 -pol i,v -join-polarizations -niter 1000 -auto-threshold 5 -multiscale -mgain 0.8 {tcf.MWA_MS}"
        validate_call(s.split())

    @pytest.mark.skip(
        reason=f"Test set fails for currently unknown reasons -- needs investigation. It is not \
        a tolerance issue, the produced DD PSF images are incorrect. It could be due to changes \
        in EveryBeam; it uses the SKA beam. It fails both with current master (10-03-2026) as \
        before having merged !910 (which touches dd psf code, but is thus not the issue)."
    )
    def test_direction_dependent_psfs(self):
        """Tests direction-dependent PSFs.
        Checks that the PSF generated which lies close to the source point is more similar to the dirty image than the one lying further away.
        """

        def get_peak_centered_normalized_subimage(img, subimage_size):
            """Get a subimage centered at the pixel with the heighest value
            Image is normalized by the heighest pixel value
            """
            # Get coordinates of the peak
            center_point_x, center_point_y = np.unravel_index(
                np.argmax(img, axis=None), img.shape
            )

            return (
                img[
                    center_point_x
                    - subimage_size // 2 : center_point_x
                    - subimage_size // 2
                    + subimage_size,
                    center_point_y
                    - subimage_size // 2 : center_point_y
                    - subimage_size // 2
                    + subimage_size,
                ]
                / img[center_point_x, center_point_y]
            )

        # Make template model image
        s = f"{tcf.WSCLEAN} -name {name('DD-PSFs')} -no-reorder -size 4800 4800 -scale 5asec -weight briggs -1 -padding 1.2 -gridder idg -grid-with-beam -beam-mode array_factor -aterm-kernel-size 15 -beam-aterm-update 120 {tcf.SKA_MS}"
        validate_call(s.split())

        # Fill model images with grid of point sources
        f_image = fits.open(name("DD-PSFs-image.fits"))
        f_beam = fits.open(name("DD-PSFs-beam.fits"))
        image_size = f_image[0].data.shape[-1]
        PSF_GRID_SIZE_1D = 3
        point_source_spacing = image_size // PSF_GRID_SIZE_1D
        position_range_1d = (
            point_source_spacing // 2
            + point_source_spacing * np.arange(PSF_GRID_SIZE_1D)
        )
        f_image[0].data[:] = 0.0
        for i in position_range_1d:
            for j in position_range_1d:
                f_image[0].data[0, 0, i, j] = 1.0 / f_beam[0].data[0, 0, i, j]
        f_image.writeto(name("DD-PSFs-model-pb.fits"), overwrite=True)

        # Predict visibilities using wsclean
        # predicted visibilities are written to the MODEL_DATA column
        s = f"{tcf.WSCLEAN} -name {name('DD-PSFs')} -no-reorder -predict -padding 1.2 -gridder idg -grid-with-beam  -beam-mode array_factor  -beam-aterm-update 120 {tcf.SKA_MS}"
        validate_call(s.split())

        # Location of a python implementation of a "deconvolution algorithm" that does
        # nothing except storing its input images to disk
        deconvolution_script = os.path.join(
            os.path.dirname(__file__), "test_deconvolution_write_input.py"
        )

        # Generate the regular (direction independent) psf
        s = f"{tcf.WSCLEAN} -name {name('NO-DD-PSFs')} -make-psf-only -data-column MODEL_DATA -no-reorder -size 4800 4800 -scale 5asec -weight briggs -1 -padding 1.2 -gridder idg -grid-with-beam -beam-mode array_factor -aterm-kernel-size 15 -beam-aterm-update 120 {tcf.SKA_MS}"
        validate_call(s.split())

        # Generate dirty image and PSF_GRID_SIZE_1D x PSF_GRID_SIZE_1D direction-dependent PSFs
        s = f"{tcf.WSCLEAN} -name {name('DD-PSFs')} -data-column MODEL_DATA -parallel-deconvolution 1600 -size 4800 4800 -scale 5asec -mgain 0.8 -niter 10000000 -abs-threshold 10.0mJy -auto-mask 5.0 -weight briggs -1 -padding 1.2 -gridder idg -grid-with-beam -beam-mode array_factor -aterm-kernel-size 15 -beam-aterm-update 120 -dd-psf-grid 3 3 -nmiter 1 -python-deconvolution {deconvolution_script} {tcf.SKA_MS}"
        validate_call(s.split())

        # Check whether the restoring beam for dd-psf and regular imaging is the same
        reference_header = fits.getheader(name("NO-DD-PSFs" + "-psf.fits"))
        ddpsf_header = fits.getheader(name("DD-PSFs" + "-image.fits"))
        assert np.isclose(
            reference_header["BMAJ"], ddpsf_header["BMAJ"], rtol=1e-3, atol=0.0
        )
        assert np.isclose(
            reference_header["BMIN"], ddpsf_header["BMIN"], rtol=1e-3, atol=0.0
        )
        assert np.isclose(
            reference_header["BPA"], ddpsf_header["BPA"], rtol=0.0, atol=0.1
        )

        SUBIMAGE_SIZE = 40
        dirty = get_peak_centered_normalized_subimage(
            fits.open(f"{name('DD-PSFs')}-dirty.fits")[0].data.squeeze()[
                :1600, :1600
            ],
            SUBIMAGE_SIZE,
        )
        psf_on_source = get_peak_centered_normalized_subimage(
            fits.open(f"{name('DD-PSFs')}-d0000-psf.fits")[0].data.squeeze(),
            SUBIMAGE_SIZE,
        )
        psf_off_source = get_peak_centered_normalized_subimage(
            fits.open(f"{name('DD-PSFs')}-d0004-psf.fits")[0].data.squeeze(),
            SUBIMAGE_SIZE,
        )

        # Verify that the psf generated at the location of a point source
        # is indeed a better match then a psf for a different location
        expected_improvement_factor = 0.3
        assert np.sqrt(
            np.mean(np.square(dirty - psf_on_source))
        ) < expected_improvement_factor * np.sqrt(
            np.mean(np.square(dirty - psf_off_source))
        )

        num_psfs = PSF_GRID_SIZE_1D * PSF_GRID_SIZE_1D

        dirty = []
        psf = []

        # Load the psfs and dirty images that were stored by the dummy deconvolution algorithm
        for i in range(num_psfs):
            dirty.append(
                get_peak_centered_normalized_subimage(
                    np.load(
                        f"{name(f'test-deconvolution-write-input-dirty-{i}.npy')}"
                    )[0][0],
                    SUBIMAGE_SIZE,
                )
            )
            psf.append(
                get_peak_centered_normalized_subimage(
                    np.load(
                        f"{name(f'test-deconvolution-write-input-psf-{i}.npy')}"
                    )[0],
                    SUBIMAGE_SIZE,
                )
            )

        # Create a difference matrix of rms differences between all pairs of
        # dirty images and psfs.
        # The best match should occur when psf and dirty image index match,
        # i.e. on the diagonal of the difference matrix
        diff = np.zeros((num_psfs, num_psfs))
        for i in range(num_psfs):
            for j in range(num_psfs):
                diff[i, j] = np.sqrt(np.mean(np.square(dirty[i] - psf[j])))

        # Assert that for each dirty image, the best match is indeed the psf
        # with the same index
        assert all(np.argmin(diff, axis=0) == np.arange(num_psfs))

    def test_read_only_ms(self):
        chmod = f"chmod a-w -R {tcf.MWA_MS}"
        validate_call(chmod.split())
        try:
            # When "-no-update-model-required" is specified, processing a read-only measurement set should be possible.
            s = f"{tcf.WSCLEAN} -interval 10 20 -no-update-model-required -name {name('readonly-ms')} -auto-threshold 0.5 -auto-mask 3 \
                -mgain 0.95 -nmiter 2 -multiscale -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
            validate_call(s.split())
        finally:
            chmod = f"chmod u+w -R {tcf.MWA_MS}"
            validate_call(chmod.split())

    def test_rr_polarization(self):
        s = f"{tcf.WSCLEAN} -pol rr -name {name('gmrt-rr')} -mgain 0.8 -niter 1 -size 512 512 -scale 10asec -gridder wstacking {tcf.GMRT_MS}"
        validate_call(s.split())
        rms_dirty = compute_rms(f"{name('gmrt-rr')}-dirty.fits")
        rms_image = compute_rms(f"{name('gmrt-rr')}-image.fits")
        # This was 0.215 when measured
        assert rms_dirty > 0.2 and rms_dirty < 0.22
        assert rms_dirty > rms_image

    def test_gmrt_beam(self):
        require_everybeam()
        s = f"{tcf.WSCLEAN} -pol rr -name {name('gmrt-beam')} -apply-primary-beam -mgain 0.8 -size 512 512 -scale 10asec -gridder wstacking {tcf.GMRT_MS}"
        validate_call(s.split())
        rms_beam = compute_rms(f"{name('gmrt-beam')}-beam-0.fits")
        # This was measured at 0.6306
        assert rms_beam > 0.61 and rms_beam < 0.65
        rms_corrected = compute_rms(f"{name('gmrt-beam')}-image-pb.fits")
        # Measured at 0.45849
        assert rms_corrected > 0.42 and rms_corrected < 0.49

    def test_mf_full_polarization_beam_correction(self):
        require_everybeam()
        prefix = name("mf-full-pol-beam")
        s = f"{tcf.WSCLEAN} -name {prefix} {tcf.DIMS_LARGE} -interval 10 12 -mwa-path . -channels-out 2 -apply-primary-beam -pol iquv -link-polarizations i -mgain 0.8 -niter 1000 -auto-threshold 6 -size 512 512 -scale 2amin {tcf.MWA_MS}"
        validate_call(s.split())

        assert os.path.isfile(prefix + "-0000-psf.fits")
        assert os.path.isfile(prefix + "-0001-psf.fits")
        assert os.path.isfile(prefix + "-MFS-psf.fits")
        for image_type in [
            "dirty",
            "image",
            "image-pb",
            "model",
            "model-pb",
            "residual",
            "residual-pb",
        ]:
            for pol_type in ["I", "Q", "U", "V"]:
                postfix = pol_type + "-" + image_type + ".fits"
                image_name = prefix + "-0000-" + postfix
                assert os.path.isfile(image_name)
                image_name = prefix + "-0001-" + postfix
                assert os.path.isfile(image_name)
                image_name = prefix + "-MFS-" + postfix
                assert os.path.isfile(image_name)

    def test_iquv_facet_beam_corrections(self):
        require_everybeam()
        make_lofar_region_file()
        make_lofar_model_file()
        # Dp3 is used to predict 5 sources with different IQUV values into the measurement set
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[predict] predict.sourcedb=testmodel.txt predict.usebeammodel=True"
        validate_call(dp3_run.split())

        # Run a I-only deconvolution with facets and beam
        base_cmd = f"""{tcf.WSCLEAN} -name facet-iquv-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-size 2500 2500 -scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8
-nmiter 1 -maxuvw-m 20000"""
        cmd = base_cmd + " 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-iquv-corrections-image-pb.fits"
        )

        # Check consistency of Stokes I predict
        predict_base_cmd = f"""{tcf.WSCLEAN} -predict -name facet-iquv-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-maxuvw-m 20000 -model-column PREDICTED_DATA"""
        predict_cmd = predict_base_cmd + " 3c196-simulation.ms"
        validate_call(predict_cmd.split())

        taql_cmd = f"select PREDICTED_DATA-MODEL_DATA FROM 3c196-simulation.ms WHERE sumsqr(UVW) < 20000*20000 && ANY(PREDICTED_DATA-MODEL_DATA > 1e-3)"
        assert_taql(taql_cmd, 0)

        # Run a full IQUV deconvolution
        cmd = base_cmd + " -pol iquv -join-polarizations 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-iquv-corrections-I-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, 1.0, "facet-iquv-corrections-Q-image-pb.fits"
        )
        check_image_pixel(
            negative_q_source_pos,
            -1.0,
            "facet-iquv-corrections-Q-image-pb.fits",
        )
        check_image_pixel(
            u_source_pos, 1.0, "facet-iquv-corrections-U-image-pb.fits"
        )
        check_image_pixel(
            v_source_pos, 1.0, "facet-iquv-corrections-V-image-pb.fits"
        )

        # Check consistency of IQUV predict
        predict_cmd = predict_base_cmd + " -pol iquv 3c196-simulation.ms"
        # TODO this is not working yet: issue with join-polarizations
        # validate_call(predict_cmd.split())
        # assert_taql(taql_cmd, 0)

        # Run a XX,YY deconvolution
        cmd = (
            base_cmd
            + " -pol xx,yy -join-polarizations -squared-channel-joining 3c196-simulation.ms"
        )
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-iquv-corrections-XX-image-pb.fits"
        )
        check_image_pixel(
            i_source_pos, 1.0, "facet-iquv-corrections-YY-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, 1.0, "facet-iquv-corrections-XX-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, -1.0, "facet-iquv-corrections-YY-image-pb.fits"
        )
        check_image_pixel(
            negative_q_source_pos,
            -1.0,
            "facet-iquv-corrections-XX-image-pb.fits",
        )
        check_image_pixel(
            negative_q_source_pos,
            1.0,
            "facet-iquv-corrections-YY-image-pb.fits",
        )

        # Check consistency of XXYY predict
        predict_cmd = (
            predict_base_cmd
            + " -pol xxyy -join-polarizations 3c196-simulation.ms"
        )
        # TODO this is not working yet: issue with join-polarizations
        # validate_call(predict_cmd.split())
        # assert_taql(taql_cmd, 0)

    def test_duplicate_facet_names(self):
        require_everybeam()
        make_lofar_region_file(True)
        make_lofar_model_file(True)

        # Create the solution file
        solution_file = "duplicate_facet_names.h5"
        make_h5parm(solution_file, "scalar", 1)
        set_test_gains_in_solution_file(solution_file)

        # Predict 5 Stokes I sources into the measurement set
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[h5parmpredict] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000"
        validate_call(dp3_run.split())

        # Run a I-only deconvolution with facets and beam
        base_cmd = f"""{tcf.WSCLEAN} -name duplicate_facet_names
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-apply-facet-solutions {solution_file} amplitude000,phase000 -size 2500 2500
-scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8
-nmiter 1 -maxuvw-m 20000"""
        cmd = base_cmd + " 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "duplicate_facet_names-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, 1.0, "duplicate_facet_names-image-pb.fits"
        )
        check_image_pixel(
            negative_q_source_pos, 1.0, "duplicate_facet_names-image-pb.fits"
        )
        check_image_pixel(
            u_source_pos, 1.0, "duplicate_facet_names-image-pb.fits"
        )
        check_image_pixel(
            v_source_pos, 1.0, "duplicate_facet_names-image-pb.fits"
        )

        # Check consistency of Stokes I predict
        predict_base_cmd = f"""{tcf.WSCLEAN} -predict -name duplicate_facet_names
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-apply-facet-solutions {solution_file} amplitude000,phase000
-maxuvw-m 20000 -model-column PREDICTED_DATA"""
        predict_cmd = predict_base_cmd + " 3c196-simulation.ms"
        validate_call(predict_cmd.split())

        taql_cmd = f"select PREDICTED_DATA-MODEL_DATA FROM 3c196-simulation.ms WHERE sumsqr(UVW) < 20000*20000 && ANY(ABS(PREDICTED_DATA-MODEL_DATA) > 1e-3)"
        assert_taql(taql_cmd, 0)

    def test_facet_scalar_corrections(self):
        make_lofar_region_file()
        make_lofar_model_file()
        solution_file = "scalar_correction_solutions.h5"
        make_h5parm(solution_file, "scalar", 1)
        set_test_gains_in_solution_file(solution_file)

        # Dp3 is used to predict 5 sources with different IQUV values into the measurement set
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[h5parmpredict] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000"
        validate_call(dp3_run.split())

        base_cmd = f"""{tcf.WSCLEAN} -name facet-scalar-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -size 2500 2500
-apply-facet-solutions {solution_file} amplitude000,phase000
-scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8
-nmiter 1 -maxuvw-m 20000"""
        cmd = base_cmd + " -scalar-visibilities 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-scalar-corrections-image-pb.fits"
        )

        # These next calls check if a predict results in the same values as what the previous deconvolution run produced
        predict_cmd = f"""{tcf.WSCLEAN} -predict -name facet-scalar-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -size 2500 2500
-apply-facet-solutions {solution_file} amplitude000,phase000
-scale 10asec -maxuvw-m 20000 -model-column PREDICTED_DATA 3c196-simulation.ms"""
        validate_call(predict_cmd.split())

        taql_cmd = f"select PREDICTED_DATA-MODEL_DATA FROM 3c196-simulation.ms WHERE sumsqr(UVW) < 20000*20000 && ANY(PREDICTED_DATA-MODEL_DATA > 1e-3)"
        assert_taql(taql_cmd, 0)

    def test_iquv_facet_dual_corrections(self):
        require_everybeam()
        make_lofar_region_file()
        # Perform simple solve to get a hdf5 parm file
        solution_file = "dual_correction_solutions.h5"
        make_h5parm(solution_file, "diagonal", 1)
        set_test_gains_in_solution_file(solution_file)

        # Dp3 is used to predict 5 sources with different IQUV values into the measurement set
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[h5parmpredict] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000"
        validate_call(dp3_run.split())

        base_cmd = f"""{tcf.WSCLEAN} -name facet-dual-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-apply-facet-solutions {solution_file} amplitude000,phase000 -size 2500 2500
-scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8 -nmiter 1
-maxuvw-m 20000 -no-update-model-required"""
        cmd = base_cmd + " 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-dual-corrections-image-pb.fits"
        )

        cmd = base_cmd + " -pol iquv -join-polarizations 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-dual-corrections-I-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, 1.0, "facet-dual-corrections-Q-image-pb.fits"
        )
        check_image_pixel(
            negative_q_source_pos,
            -1.0,
            "facet-dual-corrections-Q-image-pb.fits",
        )
        check_image_pixel(
            u_source_pos, 1.0, "facet-dual-corrections-U-image-pb.fits"
        )
        check_image_pixel(
            v_source_pos, 1.0, "facet-dual-corrections-V-image-pb.fits"
        )

        # Prepare for applying solutions to diagonal (XX,YY) vis. To do so, first
        # apply the beam so that the element's projection effect are removed. For diagonal
        # visibilities, we want to have as little power in xy,yx as possible, since it is 'lost'.
        dp3_run = f"DP3 msin=3c196-simulation.ms msout= steps=[applybeam]"
        validate_call(dp3_run.split())

        check_preapplied_beam_parameters("3c196-simulation.ms")

        cmd = base_cmd + " -diagonal-visibilities 3c196-simulation.ms"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "facet-dual-corrections-image-pb.fits"
        )

    def test_time_bda_facet_dual_corrections(self):
        """
        Predict a skymodel with corruptions in DP3, writing the output with BDA.
        Check that wsclean corrects for the corruptions correctly.
        """
        require_everybeam()
        make_lofar_region_file()
        make_lofar_model_file()
        solution_file = "time_bda_dual_correction_solutions.h5"
        make_h5parm(solution_file, "diagonal", 8)
        set_test_gains_in_solution_file(solution_file)

        bda_set = "3c196-simulation-time-bda.ms"
        # Dp3 is used to predict 5 sources with different IQUV values into the measurement set
        # The input MS has 12 second intervals. We limit averaging to 8 timesteps, so 96 seconds.
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout={bda_set} msout.overwrite=True steps=[h5parmpredict,bda] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000 bda.timebase=200 bda.maxinterval=96.0 bda.type=bdaaverager bda.minchannels=1 bda.frequencybase=0.0"
        validate_call(dp3_run.split())

        base_cmd = f"""{tcf.WSCLEAN}
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-apply-facet-solutions {solution_file} amplitude000,phase000 -size 2500 2500
-scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8 -nmiter 1
-maxuvw-m 20000 -no-update-model-required"""
        cmd = f"{base_cmd} -name time-bda-facet-corrections {bda_set}"
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "time-bda-facet-corrections-image-pb.fits"
        )

        # Prepare for applying solutions to diagonal (XX,YY) vis. To do so, first
        # apply the beam so that the element's projection effect is removed. For diagonal
        # visibilities, we want to have as little power in xy,yx as possible, since it is 'lost'.
        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout={bda_set} msout.overwrite=True steps=[h5parmpredict,applybeam,bda] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000 bda.timebase=200 bda.maxinterval=96.0 bda.type=bdaaverager bda.minchannels=1 bda.frequencybase=0.0"
        validate_call(dp3_run.split())

        check_preapplied_beam_parameters(bda_set)

        cmd = (
            base_cmd
            + f" -diagonal-visibilities -name time-bda-facet-beam-applied {bda_set}"
        )
        validate_call(cmd.split())

        check_image_pixel(
            i_source_pos, 1.0, "time-bda-facet-beam-applied-image-pb.fits"
        )

    @pytest.mark.parametrize(
        "use_bda", ("without bda", "bda", "bda with shared facets")
    )
    def test_frequency_bda_facet_dual_corrections(
        self, mwa_model_file_fixture, mwa_region_file_fixture, use_bda
    ):
        """
        The 3c196 test set used for time bda has only one frequency channel, so is not
        usable for frequency BDA. This test therefore uses the MWA set, which has
        plenty of channels. This also tests a few more things, like using DP3 for predicting
        MWA data with beam and correcting that with WSClean.

        Start by predicting a skymodel with corruptions in DP3, writing the output with BDA.
        Check that wsclean corrects for the corruptions correctly.
        """
        require_everybeam()
        solution_file = "frequency_bda_dual_correction_solutions.h5"
        make_h5parm(solution_file, "diagonal", 8, tcf.MWA_MS, 4)
        set_test_gains_in_solution_file(solution_file)

        bda_set = "mwa-simulation-frequency-bda.ms"
        # Dp3 is used to predict 5 sources with different IQUV values into the measurement set
        # The input MS has 12 second intervals. We limit averaging to 8 timesteps, so 96 seconds.
        steps = (
            "phaseshift,h5parmpredict"
            if use_bda == "without bda"
            else "phaseshift,h5parmpredict,bda"
        )
        dp3_run = f"DP3 msin={tcf.MWA_MS} msin.ntimes=4 msout={bda_set} msout.overwrite=True steps=[{steps}] phaseshift.phasecenter=[10h12m45.111,-26d37m20.486] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000 h5parmpredict.coefficients_path=mwa_full_embedded_element_pattern.h5 h5parmpredict.applycal.missingantennabehavior=unit bda.type=bdaaverager bda.timebase=0.0 bda.frequencybase=200.0"
        validate_call(dp3_run.split())

        validate_call(f"taql update {bda_set} set FLAG=False".split())

        base_cmd = f"{tcf.WSCLEAN} -v -parallel-gridding 4 -facet-regions mwa-with-4-facets.reg -apply-facet-solutions {solution_file} amplitude000,phase000 -apply-facet-beam -size 1024 1024 -scale 1amin -taper-gaussian 5amin -niter 1000 -mgain 0.8 -nmiter 1 -no-update-model-required -mwa-path . -pb-grid-size 32 -no-solution-directions-check"
        if use_bda == "bda with shared facets":
            base_cmd += " -shared-facet-reads -shared-facet-writes"
        cmd = f"{base_cmd} -name frequency-bda-facet-corrections {bda_set}"
        validate_call(cmd.split())

        margin = 0.1
        top_right_pos = (0, 0, 975, 977)
        top_left_pos = (0, 0, 955, 47)
        bottom_right_pos = (0, 0, 71, 945)
        bottom_left_pos = (0, 0, 95, 101)
        positions = [
            top_right_pos,
            top_left_pos,
            bottom_right_pos,
            bottom_left_pos,
        ]
        for position in positions:
            check_image_pixel(
                position,
                1.0,
                "frequency-bda-facet-corrections-image-pb.fits",
                margin,
            )

    @pytest.mark.parametrize(
        "mode", ("single psf", "smeared dd psfs", "facet corrections")
    )
    def test_frequency_bda_shared_facets(
        self, mwa_model_file_fixture, mwa_region_file_fixture, mode
    ):
        """
        Check that shared facet reads and writes of a set with frequency BDA
        give the same results as reading and writing per facet. The second
        major iteration makes the residual depend on the predicted model
        visibilities, so that the shared writes are covered too. With shared
        reads, facet corrections and the rotation and smearing of direction
        dependent psfs are applied while gridding, which is why these are
        tested as well.
        """
        bda_set = "mwa-simulation-frequency-bda-shared.ms"
        dp3_run = f"DP3 msin={tcf.MWA_MS} msin.ntimes=4 msout={bda_set} msout.overwrite=True steps=[phaseshift,predict,bda] phaseshift.phasecenter=[10h12m45.111,-26d37m20.486] predict.sourcedb=testmodel.txt bda.type=bdaaverager bda.timebase=0.0 bda.frequencybase=200.0"
        validate_call(dp3_run.split())

        validate_call(f"taql update {bda_set} set FLAG=False".split())

        base_cmd = f"{tcf.WSCLEAN} -parallel-gridding 4 -facet-regions mwa-with-4-facets.reg -size 1024 1024 -scale 1amin -taper-gaussian 5amin -niter 1000 -mgain 0.8 -nmiter 2 -no-solution-directions-check"
        image_types = ["dirty", "residual", "model", "image"]
        if mode == "smeared dd psfs":
            base_cmd += " -dd-psf-grid 2 2 -parallel-deconvolution 512 -apply-time-frequency-smearing"
            image_types += [f"d{index:04d}-psf" for index in range(4)]
        else:
            image_types.append("psf")
        if mode == "facet corrections":
            require_everybeam()
            solution_file = "frequency_bda_shared_facets_solutions.h5"
            make_h5parm(solution_file, "diagonal", 8, tcf.MWA_MS, 4)
            set_test_gains_in_solution_file(solution_file)
            base_cmd += f" -apply-facet-solutions {solution_file} amplitude000,phase000 -apply-facet-beam -mwa-path . -pb-grid-size 32"
        per_facet_name = name("frequency-bda-per-facet")
        shared_name = name("frequency-bda-shared")
        validate_call(f"{base_cmd} -name {per_facet_name} {bda_set}".split())
        validate_call(
            f"{base_cmd} -shared-facet-reads -shared-facet-writes -name {shared_name} {bda_set}".split()
        )

        for image_type in image_types:
            compare_cleaned_images_equivalence(
                f"{per_facet_name}-{image_type}.fits",
                f"{shared_name}-{image_type}.fits",
                rms_target_pct=0.0005,
                lenient_drms_factor=0.0005,
            )

    def test_multi_spectral_window_shared_facets(
        self, mwa_model_file_fixture, mwa_region_file_fixture
    ):
        """
        Check that shared facet reads and writes with facet corrections give
        the same results as reading and writing per facet, for a set with two
        spectral windows that differ in their number of channels. The gains
        depend on frequency, so that every spectral window needs its own
        solutions. The second major iteration makes the residual depend on
        the predicted model visibilities, so that the shared writes are
        covered too. Smeared direction dependent psfs are compared as well,
        since shared reads rotate and smear them while gridding.
        """
        require_everybeam()
        solution_file = "multi_spectral_window_solutions.h5"
        make_h5parm(solution_file, "diagonal", 8, tcf.MWA_MS, 4)
        set_test_gains_in_solution_file(solution_file)
        with h5py.File(solution_file, "a") as table:
            # times, freq, ant, dir, pol
            amplitudes = table["sol000/amplitude000/val"]
            slope = np.linspace(1.0, 1.8, amplitudes.shape[1])
            amplitudes[...] *= slope[
                np.newaxis, :, np.newaxis, np.newaxis, np.newaxis
            ]

        single_window_set = "mwa-simulation-single-spectral-window.ms"
        dp3_run = f"DP3 msin={tcf.MWA_MS} msin.ntimes=4 msout={single_window_set} msout.overwrite=True steps=[phaseshift,h5parmpredict] phaseshift.phasecenter=[10h12m45.111,-26d37m20.486] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=amplitude000 h5parmpredict.coefficients_path=mwa_full_embedded_element_pattern.h5 h5parmpredict.applycal.missingantennabehavior=unit"
        validate_call(dp3_run.split())
        validate_call(
            f"taql update {single_window_set} set FLAG=False".split()
        )

        multi_window_set = "mwa-simulation-two-spectral-windows.ms"
        if os.path.isdir(multi_window_set):
            shutil.rmtree(multi_window_set)
        split_into_two_spectral_windows(
            single_window_set, multi_window_set, 128
        )

        base_cmd = f"{tcf.WSCLEAN} -parallel-gridding 4 -facet-regions mwa-with-4-facets.reg -apply-facet-solutions {solution_file} amplitude000,phase000 -apply-facet-beam -size 1024 1024 -scale 1amin -taper-gaussian 5amin -niter 1000 -mgain 0.8 -nmiter 2 -mwa-path . -pb-grid-size 32"
        per_facet_name = name("multi-spectral-window-per-facet")
        shared_name = name("multi-spectral-window-shared")
        validate_call(
            f"{base_cmd} -name {per_facet_name} {multi_window_set}".split()
        )
        validate_call(
            f"{base_cmd} -shared-facet-reads -shared-facet-writes -name {shared_name} {multi_window_set}".split()
        )

        for image_type in ["dirty", "residual", "model", "image", "psf"]:
            compare_cleaned_images_equivalence(
                f"{per_facet_name}-{image_type}.fits",
                f"{shared_name}-{image_type}.fits",
                rms_target_pct=0.0005,
                lenient_drms_factor=0.0005,
            )
        # The corrections should restore the flux density of the sources.
        for position in [(0, 0, 975, 977), (0, 0, 71, 945), (0, 0, 95, 101)]:
            check_image_pixel(
                position, 1.0, f"{shared_name}-image-pb.fits", 0.1
            )

        # With shared reads, the rotation and smearing of direction dependent
        # psfs are applied while gridding, by the same callback as the facet
        # corrections.
        psf_cmd = f"{tcf.WSCLEAN} -parallel-gridding 4 -facet-regions mwa-with-4-facets.reg -size 1024 1024 -scale 1amin -taper-gaussian 5amin -niter 1000 -mgain 0.8 -nmiter 2 -dd-psf-grid 2 2 -parallel-deconvolution 512 -apply-time-frequency-smearing"
        per_facet_psf_name = name("multi-spectral-window-psfs-per-facet")
        shared_psf_name = name("multi-spectral-window-psfs-shared")
        validate_call(
            f"{psf_cmd} -name {per_facet_psf_name} {multi_window_set}".split()
        )
        validate_call(
            f"{psf_cmd} -shared-facet-reads -shared-facet-writes -name {shared_psf_name} {multi_window_set}".split()
        )
        for image_type in ["dirty", "residual", "model", "image"] + [
            f"d{index:04d}-psf" for index in range(4)
        ]:
            compare_cleaned_images_equivalence(
                f"{per_facet_psf_name}-{image_type}.fits",
                f"{shared_psf_name}-{image_type}.fits",
                rms_target_pct=0.0005,
                lenient_drms_factor=0.0005,
            )

        # The order of the data descriptors should not affect the results.
        swapped_set = "mwa-simulation-swapped-spectral-windows.ms"
        if os.path.isdir(swapped_set):
            shutil.rmtree(swapped_set)
        shutil.copytree(multi_window_set, swapped_set)
        swap_spectral_windows(swapped_set)
        swapped_name = name("multi-spectral-window-swapped")
        validate_call(
            f"{base_cmd} -shared-facet-reads -shared-facet-writes -name {swapped_name} {swapped_set}".split()
        )
        for image_type in ["dirty", "residual", "model", "image", "psf"]:
            compare_cleaned_images_equivalence(
                f"{shared_name}-{image_type}.fits",
                f"{swapped_name}-{image_type}.fits",
                rms_target_pct=0.0005,
                lenient_drms_factor=0.0005,
            )

        # The gridder requires ascending channel frequencies, which should be
        # reported before the gridding starts. A negative return code means
        # that the program was ended by a signal instead.
        reverse_channel_frequencies(swapped_set, 1)
        result = subprocess.run(
            f"{base_cmd} -shared-facet-reads -shared-facet-writes -name {swapped_name} {swapped_set}".split()
        )
        assert result.returncode > 0

    def test_full_jones_facet_corrections(self):
        require_everybeam()
        make_lofar_region_file()
        make_lofar_model_file()
        solution_file = "full_jones_correction_solutions.h5"
        make_h5parm(solution_file, "fulljones", 1)

        with h5py.File(solution_file, "a") as table:
            solset = table["sol000"]
            n_directions = solset["amplitude000/val"].shape[3]
            for i in range(0, n_directions):
                # times, freq, ant, dir, pol
                solset["amplitude000/val"][:, :, :, i, :] = [
                    0,
                    i + 2,
                    i + 2,
                    0,
                ]
                solset["phase000/val"][:, :, :, i, :] = [-0.1, 0.1, -0.2, 0.15]
            solset["amplitude000/weight"][:] = 1
            solset["phase000/weight"][:] = 1

        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[h5parmpredict] h5parmpredict.sourcedb=testmodel.txt h5parmpredict.usebeammodel=True h5parmpredict.applycal.parmdb={solution_file} h5parmpredict.applycal.correction=fulljones h5parmpredict.applycal.soltab=[amplitude000,phase000]"
        validate_call(dp3_run.split())

        wsclean_run = f"""{tcf.WSCLEAN} -name full-jones-facet-corrections
-parallel-gridding 4 -facet-regions 3c196-with-5-facets.reg -apply-facet-beam
-apply-facet-solutions {solution_file} amplitude000,phase000 -size 2500 2500
-scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8 -nmiter 1
-maxuvw-m 20000 -no-update-model-required  -pol iquv -join-polarizations
3c196-simulation.ms"""
        validate_call(wsclean_run.split())

        check_image_pixel(
            i_source_pos, 1.0, "full-jones-facet-corrections-I-image-pb.fits"
        )
        check_image_pixel(
            q_source_pos, 1.0, "full-jones-facet-corrections-Q-image-pb.fits"
        )
        check_image_pixel(
            negative_q_source_pos,
            -1.0,
            "full-jones-facet-corrections-Q-image-pb.fits",
        )
        check_image_pixel(
            u_source_pos, 1.0, "full-jones-facet-corrections-U-image-pb.fits"
        )
        check_image_pixel(
            v_source_pos, 1.0, "full-jones-facet-corrections-V-image-pb.fits"
        )

    def test_facet_beam_source_list(self):
        require_everybeam()
        # This test first predicts 5 sources into 2 facet. Each facet contains a source at the
        # facet centre, and one or two away from the centre. After that, the set is imaged and
        # corrected with the facet beam. This should output facet-beam corrected files with
        # suffix "-fpb". This test then draws the txt fpb source model files using wsclean's
        # sub-pixel rending, and compares the fpb fits file from wsclean with the rendered
        # image.
        #
        # Dp3 is used to predict five 1 Jy sources into the measurement set.
        # The sources are divided like this:
        # <-A  / ->B
        #     /
        #   T/
        #   /
        # L/C R
        # /
        #   B
        model_str = """Format = Name, Patch, Type, Ra, Dec, I, SpectralIndex, LogarithmicSI, ReferenceFrequency='150.e6', MajorAxis, MinorAxis, Orientation
    ,A,POINT, 08:03:36.0, 48.13.03.000,
    ,B,POINT, 08:23:36.0, 48.13.03.000,
    centre, A, POINT, 08:13:36.0, 48.13.03.000, 1, [0.0], false, , , ,
    left, B, POINT, 08:23:36.0, 48.13.03.000, 1, [0.0], false, , , ,
    right, A, POINT, 08:03:36.0, 48.13.03.000, 1, [0.0], false, , , ,
    top, B, POINT, 08:13:36.0, 49.45.00.000, 1, [0.0], false, , , ,
    bottom, A, POINT, 08:13:36.0, 47.15.00.000, 1, [0.0], false, , , ,
    """
        with open("source-list-test-model.txt", "w") as f:
            f.write(model_str)

        # Facet vertices, used to assemble the region file below:
        # left bottom = 170.51499,-18.67893
        # right bottom = 90.54899,-22.65230
        # top left = 245.26832,39.29522
        # top right = 1.53191,39.29548
        # top-centre centre = 123.4416667,48.9844444
        # centre left-centre = 124.8125000,48.2230556
        facets_3c196 = """# Region file format: DS9 version 4.1
global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1
fk5

polygon(170.51499,-18.67893,245.26832,39.29522,1.53191,39.29548,123.4416667,48.9844444,124.8125000,48.2230556)
point(125.9, 48.2175) # text=left
polygon(170.51499,-18.67893,124.8125000,48.2230556,123.4416667,48.9844444,1.53191,39.29548,90.54899,-22.65230)
point(120.9, 48.2175) # text=right
"""
        with open("3c196-with-2-facets.reg", "w") as f:
            f.write(facets_3c196)

        dp3_run = f"DP3 msin={tcf.LOFAR_3C196_MS} msout=3c196-simulation.ms msout.overwrite=True steps=[predict] predict.sourcedb=source-list-test-model.txt predict.usebeammodel=True"
        validate_call(dp3_run.split())

        # Run deconvolution with facets and beam
        cmd = f"""{tcf.WSCLEAN} -name facet-source-list
-parallel-gridding 4 -facet-regions 3c196-with-2-facets.reg -apply-facet-beam
-size 2500 2500 -scale 10asec -taper-gaussian 1amin -niter 1000 -mgain 0.8
-nmiter 1 -maxuvw-m 20000 -save-source-list -no-update-model-required 3c196-simulation.ms"""
        validate_call(cmd.split())

        assert os.path.exists("facet-source-list-sources.txt")
        assert os.path.exists("facet-source-list-sources-pb.txt")
        assert os.path.exists("facet-source-list-sources-fpb.txt")

        check_image_pixel(i_source_pos, 1.0, "facet-source-list-image-pb.fits")

        # Draw the model to a fits file and check if the rendered model is similar to the model-fpb.fits file
        cmd = f"{tcf.WSCLEAN} -scale 10asec -size 2500 2500 -v -draw-model facet-source-list-sources-fpb.txt -name draw-facet-source-list 3c196-simulation.ms/"
        validate_call(cmd.split())
        with fits.open(
            "draw-facet-source-list-term-0.fits"
        ) as image1, fits.open("facet-source-list-model-fpb.fits") as image2:
            values1 = image1[0].data[:]
            values2 = image2[0].data[:]
            # sum instead of all() is used because it gives slightly more info if failed
            # 1e-4 gives 11 errors. While this is pretty accurate, it shouldn't be necessary. I think
            # this might be due to the subpixel renderer having a subtle one sub-pixel off error,
            # as the model shows weak sinc patterns around the sources.
            assert (abs(values1 - values2) >= 1e-3).sum() == 0
