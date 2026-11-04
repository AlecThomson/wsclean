In-memory interface
===================

Applications can use the in-memory interface to integrate WSClean into pipelines that keep their data in memory, without first writing the visibilities to disk.

The interface is declared in the `wsclean.h <https://gitlab.com/aroffringa/wsclean/-/blob/master/interface/wsclean.h>`_ header file installed under ``<install prefix>/include/wsclean/``. Other software can use the interface by including the header file with:

.. code-block:: C++

    #include <wsclean/wsclean.h>

and linking the software against the WSClean shared library (normally called ``libwsclean.so``).

Using the interface
-------------------

In-memory imaging can be performed by calling the following function:

.. code-block:: C++

    void Image(const std::string& command_line_parameters,
               std::vector<InMemoryMs>&& ms_list,
               std::string_view prefix_name = {});

The function performs imaging synchronously and returns only after imaging has finished. The function takes command-line parameters that define the imaging mode and settings. These parameters should not include the path to an on-disk Measurement Set, as would normally be specified when invoking WSClean from the command line. Instead, the input data is provided as a list of ``InMemoryMs`` structures. This list is passed as an r-value reference, which means that WSClean will take the data from the caller, and the lifetime of the data will end once imaging is finished.

Each ``InMemoryMs`` structure contains data similar to that stored in a Casacore Measurement Set. This includes metadata required for imaging, such as the phase centre and channel frequencies, as well as a vector of rows containing the visibility data, weights, and other per-row metadata, such as the time corresponding to the row. The full definitions of ``InMemoryMs`` and its associated row structures are available in `inmemoryms.h <https://gitlab.com/aroffringa/wsclean/-/blob/master/interface/inmemoryms.h>`_.

The final parameter allows specifying a prefix for the output filenames. The prefix can also be specified using the ``-name <prefix>`` command-line option. Providing it as a separate parameter makes it easier to set the output filenames programmatically. If both ``-name`` and ``prefix_name`` are non-empty, the ``prefix_name`` parameter will take precedence.

Even though the data remains in-memory, the produced FITS images are stored on disk. For more expensive imaging commands, WSClean might also still make use of temporary files to avoid storing data in memory that is temporarily not needed.

By default, WSClean writes log messages to the terminal. If this output is undesirable, the ``-quiet`` option can be added to the command line string to suppress it. In this case, only warnings and errors are displayed.

Supported options
-----------------

The interface supports the same command-line parameters as regular imaging from on-disk Measurement Sets, with one exception: Currently, EveryBeam requires an on-disk measurement set to function. For that reason, primary beam correction using EveryBeam is currently not possible, but is planned for a future version.

Integration with DP3
--------------------

The DP3 software makes use of the in-memory interface in its `Image step <https://dp3.readthedocs.io/en/latest/steps/Image.html>`_. This step allows full in-memory self-calibration or snapshot imaging.

Availability
------------

The in-memory interface was added to WSClean in :doc:`version 3.8 <changelogs/v3.8>`.
