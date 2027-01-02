W-gridding
==========

W-gridding is a wide-field gridding algorithm similar to W-stacking, but instead
of assigning every visibility to its nearest w-plane, it extends the concept
of uv-gridding to the w-direction and therefore grids each visibility to a small
range of w-planes, weighted with a kernel function.
The theoretical foundations of the algorithm are described in
`Ye, Gull, Tan & Nikolic (2021) <https://arxiv.org/abs/2101.11172>`_; a technical
description of the implementation is given in
`Arras, Reinecke, Westermann & Enßlin (2020) <https://arxiv.org/abs/2010.10122>`_.

Starting in :doc:`WSClean version 3.4 <changelogs/v3.4>`, the w-gridder is
the default gridder. It can be explicitly enabled with the command-line flag
``-gridder wgridder``.
Its accuracy can be controlled via the parameter ``-wgridder-accuracy``,
which is set to ``1e-4`` by default and can be varied in the range from ``1e-2``
(very coarse, but fast gridding) down to ``1e-12``.
This value specifies the maximum acceptable rms error of the result when compared
to a direct Fourier transform.
A value of ``1e-5`` or smaller will enable the double-precision floating
point mode of the wgridder, and larger values will use single-precision calculations.
Be aware that an accuracy as low as ``1e-12`` is not actually reachable, because
the final image is converted to single precision. 

The algorithm will select
appropriate parameters (like amount of padding, kernel shape and kernel support)
automatically to reach the requested accuracy in the least amount of time.
Therefore, many parameters accepted by ``wsclean``'s w-stacking gridder (e.g.
``-nwlayers*``, ``-grid-mode``, ``-kernel-size`` and ``-oversampling``)
will be ignored in that mode.
One parameter that can further be used to influence the gridding accuracy
is ``[-no]-small-inversion``. The default is to enable this optimization,
which speeds up imaging considerably, but be aware that it reduces the
accuracy. The requested accuracy is therefore no longer guaranteed, especially if
there is emission at the image edges.
The ``-padding`` parameter does not directly
influence the padding of the wgridder and should best be left to the default
value.

The algorithm has a very small memory footprint: it only requires storage for
a single complex w-plane, a copy of the dirty image and some indexing data
structures, which are typically much smaller than the visibility data.

Both gridding and degridding directions are available and support shared-memory
parallelization that can be controlled using the ``-j`` parameter.

The w-gridder is available since :doc:`WSClean version 2.9 <changelogs/v2.9>`,
and was further improved in speed in versions
:doc:`2.10 <changelogs/v2.10>` and :doc:`3.0 <changelogs/v3.0>`.

Using a GPU
-----------

The w-gridder can also run on a GPU, by using the
`wgridrs <https://github.com/AlecThomson/wgrid-rs>`_ library instead of DUCC. WSClean has to be
compiled with ``-DENABLE_WGRIDRS=ON``, and the library has to be built for the kind of GPU.
The following flags select it::

    wsclean -gridder wgridrs -wgridrs-gpu 0 ...

Here, ``0`` is the index of the GPU. Without ``-wgridrs-gpu``, the library uses the CPU. All other
options work as with ``-gridder wgridder``, including ``-wgridder-accuracy``. The result has the
requested accuracy with either library, but is not exactly the same.

On the CPU or a GPU, wgridrs can also apply a-terms while gridding, such as the primary beam::

    wsclean -gridder wgridrs -grid-with-beam ...

The options and output images are those that :doc:`image_domain_gridding` describes, and
``-aterm-config`` works as explained in :doc:`idg_a_term_correction`. For the primary beam, the width
of the kernel follows from the diameters of the dishes in the measurement set, unless
``-aterm-kernel-size`` is given. The images are of Stokes I, or of all Stokes parameters with
``-pol iquv``. Facets and baseline-dependent averaging are not possible together with this yet. With
``-pol i``, visibilities for which XX or YY is flagged are not used.
