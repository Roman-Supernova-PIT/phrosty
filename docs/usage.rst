.. _usage:

*****
Usage
*****

.. contents::

You need to get everything installed as described in :ref:`phrosty-installation`.  Make sure that you are in ``$RUNDIR`` (which is described in the installation instructions).

Once you're in the environment (whether it's a virtual environment or a container), ``phrosty`` may be run from the command line by running ``python packages/phrosty/phrosty/pipeline.py``.  For example, try running:

.. code-block:: console

  python packages/phrosty/phrosty/pipeline.py --help

``--help`` works even before you have set up a config, but then it only lists ``phrosty``'s own options, and the last lines say why the rest are missing.  Once ``SNPIT_CONFIG`` and ``SNPIT_DEFAULT_CONFIG`` are set (see :ref:`phrosty-installation`), it also lists every option from the config file, each of which you can override on the command line.

``phrosty``'s behavior, and where it looks to find various images and other files it needs, are defined by a yaml config file.  When you installed your environment, you pointed to a default config.  If you want to use a config file other than the default, you can either specify it with the ``-c`` argument, or just by setting the ``SNPIT_CONFIG`` environment variable.

The ``phrosty`` config file is ``packages/phrosty/phrosty_config_default.yaml``.  It reads the standard default config named by ``SNPIT_DEFAULT_CONFIG`` first (see :ref:`phrosty-installation`), and then sets the ``phrosty`` options on top of it.  All of the examples below use it.

``phrosty`` also requires csv files so it knows what images to run, as well as some additional information about each image. It needs one for science images and one for template images. There are examples in:

* ``packages/phrosty/phrosty/tests/20172782_instances_science_2.csv``
* ``packages/phrosty/phrosty/tests/20172782_instances_templates_1.csv``
* ``packages/phrosty/phrosty/tests/11_instances_science_2.csv``
* ``packages/phrosty/phrosty/tests/11_instances_templates_1.csv``

**NOTE:** The ``.csv`` files in ``phrosty/tests/`` only *list* the images to run on (path, observation ID, SCA, MJD and band); they do not contain the images.  The image files are in the separate ``photometry_test_data`` repository, which is too large to ship with ``phrosty``.  The standard default configs (``local_nodb.yaml`` and ``container_nodb.yaml``) point at the images in ``packages/photometry_test_data``, and the tests read from it too, so you need it for the tests and for the local and SMDC examples.  The NERSC example reads the full OpenUniverse 2024 images on Perlmutter instead, so it does not need it.  See :ref:`photometry-test-data`.

Running locally
===============

If you are :ref:`in the correct environment<phrosty-local>` and have checked out the :ref:`photometry_test_data<photometry-test-data>` repo, from ``$RUNDIR``, do:

.. code-block:: console

  python packages/phrosty/phrosty/pipeline.py \
  --oid 20172782 \
  -oc ou2024 \
  -b Y106 \
  -r 7.551093401915147 \
  -d -44.80718106491529 \
  -ic ou2024 \
  -t packages/phrosty/phrosty/tests/20172782_instances_templates_1.csv \
  -s packages/phrosty/phrosty/tests/20172782_instances_science_2.csv

If you are using an NVIDIA GPU, add the line ``--backend cupy``. You can also just use ``phrosty`` as a command instead of ``python packages/phrosty/phrosty/pipeline.py``, just make sure you're running from the correct directory.

Running on SMDC
===============

**Make sure you are on a compute node. If you run on a login node, you crash it for everyone.**

If you want a GPU node, do::

  salloc -p gpu-int --time=04:00:00

If you want to run on a CPU node, do::

  salloc -p mem-lg --time=04:00:00

Right now, Rick's ``romanisim`` images are on SMDC at::

  /home/rkessler/romanisim/output_images_galid_force0
  /home/rkessler/romanisim/output_images_galid_force1

where ``force0`` indicates random magnitude light curves for two events far away from their hosts, and ``force1`` is the same light curves but near their host centers.

Corresponding SNANA truth files are located at::

  /home/rkessler/romanisim/snana_sim_galid_force0
  /home/rkessler/romanisim/snana_sim_galid_force1

The SNe Ia in the sims are object IDs ``11`` and ``21``. We are going to test on ``11``.

Using a native venv
^^^^^^^^^^^^^^^^^^^

Make sure you are in :ref:`the correct environment <phrosty-smdc>`. From the ``$RUNDIR``, run:

.. code-block:: console

  SNPIT_CONFIG=packages/phrosty/phrosty_config_default.yaml python packages/phrosty/phrosty/pipeline.py \
  --oid 11 \
  -b J129 \
  -r 9.366435 \
  -d -43.958825 \
  --base-path /mnt/roman-science-east-2/snpit/snana+romanisim+romancal/ \
  -t packages/phrosty/phrosty/tests/11_instances_templates_1.csv \
  -s packages/phrosty/phrosty/tests/11_instances_science_2.csv

Remember you can add ``--backend cupy`` if you are on a GPU node.

Using the Apptainer/Singularity container
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If you are in the Singularity container discussed in `the snappl documentation about running on SMDC <https://roman-supernova-pit.github.io/snappl/environment.html#running-on-smdc>`_, ``/mnt/roman-science-east-2/snpit/snana+romanisim+romancal/`` maps to ``/ricksims``.

Do all of the things in the above link, and from ``$RUNDIR``, run the following:

.. code-block:: console

  SNPIT_CONFIG=packages/phrosty/phrosty_config_default.yaml python packages/phrosty/phrosty/pipeline.py \
  --oid 11 \
  -b J129 \
  -r 9.366435 \
  -d -43.958825 \
  --base-path /ricksims/ \
  -t packages/phrosty/phrosty/tests/11_instances_templates_1.csv \
  -s packages/phrosty/phrosty/tests/11_instances_science_2.csv

Add ``--backend cupy`` if you are on a GPU node.

.. _perlmutter-example:

Running on NERSC
================

While the previous example should have worked on NERSC/Perlmutter, this is a somewhat more realistic example.  It doesn't use the photometry test data, but rather points to the full set of OpenUniverse2024 data available on Perlmutter.  This example is primarily intended for members of the Roman SN PIT, as it will require having an account on the NERSC Perlmutter cluster, and will require reading files that may not be accessible to people who aren't in the right unix groups. This example will not work on a login node.

Pick a place to work
^^^^^^^^^^^^^^^^^^^^

Work in one of two places.  You make yourself a subdirectory underneath ``/pscratch/sd/<u>/<username>``, where ``<username>`` is your NERSC username and ``<u>`` is the first letter of your username.  (You can get to this directory with ``cd $SCRATCH``; this is your top-level scratch directory, and NERSC sets the ``SCRATCH`` environment variable to point to it.)  Alternatively, if you are on the SN PIT, you can create yourself a subdirectory somewhere underneath ``/global/cfs/cdirs/m4385/users``.  This is the shared SNPIT space on the NERSC community file system, so if you're going to work there, be aware that you're using up our shared file allocation.  At the moment, that's not a worry.

I'm going to call the place you've picked to work your "parent" directory.

Setting up the environment
^^^^^^^^^^^^^^^^^^^^^^^^^^

Get your environment set up as described under the :ref:`phrosty installation prerequisites<phrosty-nersc-perlmutter>`.

If all has gone well, you are now sitting inside a container that's ready to run phrosty.  Verify that you're in the container with ``ls -F /``.  Make sure that you see ``dia_out_dir/``, ``lc_out_dir/``, ``photometry_test_data/``, and ``phrosty_temp/`` in the list of directories.  Next, run ``nvidia-smi``, and make sure it shows you a GPU with 40GB.  Part of that output will look something like this:

.. code-block:: text

  |=========================================+========================+======================|
  |   0  NVIDIA A100-SXM4-40GB          Off |   00000000:03:00.0 Off |                    0 |
  | N/A   30C    P0             52W /  400W |       1MiB /  40960MiB |      0%      Default |
  |                                         |                        |             Disabled |

This shows a NVIDIA A100 GPU with 40GB of memory.  A different system might show:

.. code-block:: text

  |=========================================+========================+======================|
  |   0  NVIDIA GeForce RTX 3080 Ti     Off |   00000000:09:00.0  On |                  N/A |
  |  0%   60C    P8             35W /  350W |     774MiB /  12288MiB |      1%      Default |

This system has a NVIDIA RTX 3080 Ti consumer graphics card.  Notice that it only has 12288MiB of memory; 12GB of memory is not enough to run the example.

Get phrosty
^^^^^^^^^^^

In your parent directory, :ref:`clone the phrosty repository<install-from-sources>`.  For this example, you do not need to install the photometry test data.

If you are doing Roman SNPIT-related development and you need a more recent version of SFFT than what's in the docker container, :ref:`also clone the Roman SNPIT SFFT repository<install-from-sources>`.

Locate existing directories
^^^^^^^^^^^^^^^^^^^^^^^^^^^

phrosty currently reads data from the OpenUniverse sims.  On NERSC, you can find the necessary information at the following directories.  These directories will be bind-mounted to the locations in parentheses (see below re: bind mounting).

* ``/dvs_ro/cfs/cdirs/lsst/shared/external/roman-desc-sims/Roman_data`` (``/ou2024``)
* ``/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/PQ+HDF5_ROMAN+LSST_LARGE`` (``/ou2024_snana``)
* ``/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/ROMAN+LSST_LARGE_SNIa-normal`` (``/ou2024_snana_lc_dir``)
* ``/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/sims_sed_library`` (``/ou2024_sims_sed_library``)

Secure lists of images for your supernova
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Step one: Pick a supernova to run on.

For this example, we're going to run on the object with id 20172782.  In the ``examples/perlmutter`` directory under your ``phrosty`` checkout), you can find three ``.csv`` files that have information about the template and/or science images we're going to use:

* ``20172782_instances_templates_1.csv`` — a single R-band template image
* ``20172782_instances_templates_10.csv`` — 10 R-band template images
* ``20172782_instances_science.csv`` — 53 science images
* ``20172782_instances_science_2.csv`` — 2 science images

(Template images were chosen based on their simulated date relative to when the simulated supernova was active.)

For this example, you don't have to do anything, you will just use the files that are there.  However, if you are pushing this further, you will need to know how to find files, and how to construct your own ``.csv`` files.

If you look at these ``.csv`` files, there are five pieces of information on each line:

* The filename of the OpenUniverse image, relative to ``/ou2024/RomanTDS/images`` inside the container (see below).  On Perlmutter outside the container, these are relative to ``/dvs_ro/cfs/cdirs/lsst/shared/external/roman-desc-sims/Roman_data/RomanTDS/images``.
* The observation_id of the image (for OpenUniverse 2024, this corresponds to "pointing")
* The SCA on which the supernova is present for this observation_id (1-18)
* The MJD of the observation_id
* The band (filter) of the exposure (R062, Z087, Y106, J129, H158, F184, or K213)

These files must start with header ``path observation_id sca mjd band``. Columns are separated by spaces.

.. _perlmutter-interactive:

Running interactively
^^^^^^^^^^^^^^^^^^^^^

The easiest way to just run something is to do it on an interactive node on Perlmutter.  (See :ref:`below<perlmutter-running-slurm>` for running it with slurm.)

First, get yourself a session on an interactive GPU node with:

.. code-block:: console

  salloc -t 04:00:00 -A m4385 --constraint=gpu -q interactive

after a minute or so, that should log you into one of the nodes with a session that will last 4 hours.  (This is overkill; if you know it won't be that long, shorten the time after the ``-t`` flag.)  You can verify that you're on a compute node by running ``nvidia-smi``; you should see four different GPUs listed each with either 40GB or 80GB of memory, but no GPU processes running.

``cd`` into your "parent" directory (if you're not there already).

If you are not a member of the Roman SN PIT (i.e., assuming you pulled your container from :ref:`docker.io<phrosty-nersc-perlmutter>`), do:

.. code-block:: console

  podman-hpc run --gpu \
    --mount type=bind,source=$PWD,target=/home \
    --mount type=bind,source=$PSCRATCH,target=/scratch \
    --mount type=bind,source=/dvs_ro/cfs/cdirs/lsst/shared/external/roman-desc-sims/Roman_data,target=/ou2024 \
    --mount type=bind,source=/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/PQ+HDF5_ROMAN+LSST_LARGE,target=/ou2024_snana \
    --mount type=bind,source=/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/ROMAN+LSST_LARGE_SNIa-normal,target=/ou2024_snana_lc_dir \
    --mount type=bind,source=/dvs_ro/cfs/cdirs/lsst/www/DESC_TD_PUBLIC/Roman+DESC/sims_sed_library,target=/ou2024_sims_sed_library \
    --env LD_LIBRARY_PATH=/usr/lib64:/usr/lib/x86_64-linux-gnu:/usr/local/cuda/lib64:/usr/local/cuda/lib64/stubs \
    --env PYTHONPATH=/roman_imsim \
    --env OPENBLAS_NUM_THREADS=1 \
    --env MKL_NUM_THREADS=1 \
    --env NUMEXPR_NUM_THREADS=1 \
    --env OMP_NUM_THREADS=1 \
    --env VECLIB_MAXIMUM_THREADS=1 \
    --env TERM=xterm \
    --env SNPIT_CONFIG=/home/packages/phrosty/phrosty_config_default.yaml \
    --annotation run.oci.keep_original_groups=1 \
    -it \
    docker.io/rknop/roman-snpit-env:cuda-dev-0.1.41 \
    /bin/bash

If you are in the Roman SN PIT (i.e., assuming you pulled your container from :ref:`registry.nersc.gov<phrosty-nersc-perlmutter>`), instead do:

.. code-block:: console

  WHICHROMANENV=cuda-dev bash /global/cfs/cdirs/m4385/env/interactive-podman-rknop-dev.sh

If this fails, check `the snappl documentation <https://roman-supernova-pit.github.io/snappl/environment.html#databases-currently-supported>`_ for current launchers.

This will create a container image, and put in a bash shell inside the container.  This will put you inside the container.  Your prompt will change to something like ``root@56356f1a4b9b:/usr/src#`` (where the hex barf will be different every time).  At any time, run ``ls -F /``; if you see directories ``phrosty``, ``phrosty_temp``, ``dia_out_dir``, and the others that were mounted by ``interactive_podman.sh``, then you know you're working inside the container, rather than on the host machine.  Verify that the GPUs are visible inside the container with ``nvidia-smi``.

Go to the ``/home`` directory, which is where your parent directory should be mounted:

.. code-block:: console

  cd /home

The main Python executable for running the pipeline is ``phrosty/phrosty/pipeline.py``.  Run:

.. code-block:: console

  SNPIT_CONFIG=packages/phrosty/phrosty_config_default.yaml python packages/phrosty/phrosty/pipeline.py --help

to see how it works, and to see what the various parameters you can specify are.  The output will be long, because everything that's in the config file is included as something you can override on the command line.  The arguments near the top are the ones you're more likely to want to think about.  You might want to pipe the output of this ``--help`` into ``less`` so you can see what's going on.

Run this on your example lightcurve with:

.. code-block:: console

  SNPIT_CONFIG=/home/packages/phrosty/phrosty_config_default.yaml python /home/packages/phrosty/phrosty/pipeline.py \
        --oid 20172782 \
        -oc ou2024 \
        -b Y106 \
        -r 7.551093401915147 \
        -d -44.80718106491529 \
        -ic ou2024 \
        -t /home/packages/phrosty/phrosty/tests/20172782_instances_templates_1.csv \
        -s /home/packages/phrosty/phrosty/tests/20172782_instances_science_2.csv

(If you run with ``.csv`` files that have larger number of images, you probably want to set ``photometry.phrosty.nprocs`` in your config file to a larger number, or override it on the command line with ``--photometry-phrosty-nprocs N``; this is a number of parallel CPU processes that will run at once, and is limited by how many CPUs and how much memory you have available.  The code will only run one GPU process at once.  You can also try increasing ``photometry.phrosty.nwrite`` (``--photometry-phrosty-nwrite N``), the number of file writing processes, but this is more limited by filesystem performance than the number of CPUs and the amount of memory you have available.  ``phrosty_config_default.yaml`` sets both to 1.  Empirically, on Perlmutter nodes, you can go up to something like ``nprocs: 15``; while there are (many) more CPUs than that, memory is the limiting factor.  Also, empirically, on Perlmutter, you can go up to something like ``nwrite: 5`` before you reach the point of diminishing returns.  This is more variable, because whereas you have the node's CPUs to yourself, you're sharing the filesystem with the rest of the users of the system.)

If all is well, you should see a final line that looks something like:

.. code-block:: console

  [2025-01-07 18:30:05 - phrosty - INFO] Results saved to /lc_out_dir/data/20172782/07c9acbe-87c1-4b3b-a52e-1a1e8dfa968e_R062.pq

Outside the container (i.e. on Perlmutter), you should be able to find the file, named ``data/20172782/07c9acbe-87c1-4b3b-a52e-1a1e8dfa968e_R062.pq`` underneath the ``lc_out_dir`` subdirectory of your parent directory.  Congratulations, this has the lightcurve!

You will also find new files in the ``dia_out_dir/{oid}`` subdirectory (where ``{oid}`` is what you passed to ``--oid``), including several large ``.fits`` files.

.. On NERSC (NOTE: This is just for Lauren right now. They edited Rob's interactive podman to include a hook to `photometry_test_data`, and also put some Ricksims in that folder. They are trying to push it to github, but the large files are giving them issues. The interactive podman file is in `phrosty/phrosty/tests` right now.)::

..   WHICHROMANENV=cuda-dev bash phrosty/phrosty/tests/interactive-podman-rknop-dev-mod.sh

.. Do all the installation stuff, and run phrosty::

..   SNPIT_CONFIG=phrosty/tests/phrosty_test_config.yaml python phrosty/pipeline.py \
..         --oid 11 \
..         -oc manual \
..         -b J129 \
..         -r 9.366435 \
..         -d -43.958825 \
..         -ic manual_rdm \
..         --base-path /photometry_test_data/ricksims/ \
..         -t phrosty/tests/11_instances_templates_1.csv \
..         -s phrosty/tests/11_instances_science_2.csv

Running with the NSight Profiler
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When developing/debugging the pipeline, it's useful to run with a GPU-aware profiler, so you can see where the code is spending most of its time.  The huge ``roman-snpit-env:cuda-dev`` Docker image includes the NVIDIA NSight Systems profiler, and the ``phrosty`` code includes hooks to flag parts of the code to the nsight profiler.  You can generate a profile for your code by doing everything described in :ref:`perlmutter-interactive` above, only replacing the final ``python`` command with:

.. code-block:: console

  NSYS_TRACE=cuda,nvtx,cublas,cusparse,cudnn,cudla,cusolver,opengl
  NSYS_TRACE=$NSYS_TRACE,openacc,openmp,osrt,mpi,nvvideo,vulkan,python-gil
  nsys profile \
    --trace-fork-before-exec=true \
    --python-backtrace=cuda \
    --python-sampling=true \
    --trace=$NSYS_TRACE \
    -e SNPIT_CONFIG=packages/phrosty/phrosty_config_default.yaml \
    python phrosty/pipeline.py \
      --oid 20172782 \
      -oc ou2024 \
      -b Y106 \
      -r 7.551093401915147 \
      -d -44.80718106491529 \
      -ic ou2024 \
      -t phrosty/tests/20172782_instances_templates_1.csv \
      -s phrosty/tests/20172782_instances_science_2.csv

*Ideally*, this would create a file ``report1.nsys-rep`` (or ``report2.nsys-rep``, or higher numbers based on what files are already in the directory), but something about that is broken; I'm not sure what.  If that file is created, be happy.  If not, it will say something like "Importer error status: Importation failed," and will leave behind a file ``report<n>.qdstrm``.  You can copy that file to another system and manually convert it to a ``.nsys-rep`` file.  On a Linux system, if you've installed the ``nsight-compute`` and ``nsight-systems`` packages (see `Nvidia's Nsight Systems installation guide <https://docs.nvidia.com/nsight-systems/InstallationGuide/index.html>`_), you can download the ``.qdstrm`` file to your system and run::

  /opt/nvidia/nsight-systems/2025.3.2/host-linux-x64/QdstrmImporter -i <name>.qdstrm

where ``<name>.qdstrm`` is the file you downloaded.  (Note that the directory may have something other than ``2025.3.2`` in it, depending on what version you've installed.  For best compatibility with the version of Nsight in the current (as of this writing) snpit docker image, I recommend trying to install something close to ``nsight-compute-2025.3.0`` and  ``nsight-systems-2025.3.2``; exactly what is available seems to vary with time.)  This should produce a file ``<name>.nsys-rep``.

Once you have a ``<name>.nsys-rep`` file, copy it down to your local desktop if it's not there already, and run::

  nsys-ui <name>.nsys-rep

to look at the profile.

.. _perlmutter-running-slurm:

Running a SLURM batch job
^^^^^^^^^^^^^^^^^^^^^^^^^

For reference, see `the NERSC documentation on running jobs on Perlmutter <https://docs.nersc.gov/systems/perlmutter/running-jobs/>`_.  You need to set up your environment and run all of the steps above *before* "Running interactively".

**Create a job script**: to submit a job to a batch queue, you need to write a slurm script, which is just a shell script with some directives in the comments at the top.  An example script may be found in the file ``examples/perlmutter/20172782_slurm_demo.sh`` in your phrosty checkout.  If you look at this script, you will see that it contains mostly a combination of the ``podman-hpc`` and ``python phrosty/phrosty/pipeline.py`` commands above under "running interactively".  Instead of starting a shell with ``/bin/bash``, the ``podman-hpc`` command just runs the job directly.  It also adds a ``-w /home`` flag so it will be working in the right location.

At the top are the directives that control how the job is submitted.  Many of these you can leave as is.  (If you're morbidly curious, see `full documentation on the sbatch command <https://slurm.schedmd.com/sbatch.html>`_.  The ones you are most likely to want to change are

* ``#SBATCH --output <filename>`` : this is the filename that will hold all of the output written to the console for your job.  It will be written in the directory where you run ``slurm``.
* ``#SBATCH --qos shared`` : this tells slurm which queue to submit to.  See `NERSC's information on Perlmutter queues <https://docs.nersc.gov/jobs/policy/>`_.  By default, you want to submit to the ``shared`` queue.  Phrosty only currently uses a single GPU.  Each Perlmutter node has 4 GPUs, so if you submit to a queue that gives you an entire node, you're wasting it.  The shared queue has the advantage that *usually* jobs will start faster than they will on node-exclusive queues.  (You can sometimes wait days for a job on the regular queue to start!)  Additionally, our NERSC allocation will only be charged for the fraction of the node that we used.  However, when you're first testing, and you're only running a very small number of images, you might want to submit to the ``debug`` queue.  That allocates an entire node for the job, but *might* start faster than jobs on the shared queue start.  (Try the shared queue first, though, because the job may well start within a few minutes.)
* ``#SBATCH --time 00:20:00`` : This is how long the job will run before the queue manager kills it.  The default, 20 minutes, *should* be plenty of time for the sample job that has 1 template image and 53 science images.  (However, if the NERSC filesystems are behaving poorly, it may not be enough time.)  If you're running a bigger job, then you need to specify more time.  Right now, assume something like ~1-2 minutes per image (which you can divide by the number of processes you run with, ``photometry.phrosty.nprocs``; see below), plus a few minutes of overhead.  Because phrosty is under heavy development and things are changing, this number will be highly variable.

You can probably leave the rest of the flags as is.  The ``--cpus-per-task`` and ``--gpus-per-task`` flags are set so that it will only ask for a quarter of a node.  (The queue manager is very particular about numbers passed to GPU nodes on the shared queue.  It needs you to ask for exactly 32 CPU cores for each GPU, and it needs you to ask for *exactly* the right amount of memory.  The extra comment marks on the ``####SBATCH --mem`` line tell slurm to ignore it, as it seems to get the default right, and it's not worth fiddling with it to figure out what you should ask for.  A simple calculation would suggest that 64GB per GPU is what you should ask for, but when you do that, slurm thinks you're asking for 36 CPUs worth of memory, not 32 CPUs worth of memory.  The actual number is something like 56.12GB, but again, since the default seems to do the right thing, it's not worth fiddling with this.)

If you look at the script that the job runs, ``examples/perlmutter/20172782_slurm_demo_bashinstall.sh``, you will see that the number of parallel worker jobs that phrosty uses is set to 9 (``--photometry-phrosty-nprocs 9`` as a flag to ``python phrosty/pipeline.py``, which overrides ``photometry.phrosty.nprocs`` in the config file).  The total number of processes that the python program runs at once is this, plus the number of FITS writer processes (given by ``--photometry-phrosty-nwrite``, or ``photometry.phrosty.nwrite`` in the config file), plus one for the master process that launches all of the others.   You will notice that this total is less than the 32 CPUs that we nominally have.  To be safe, assume that each of the ``nprocs`` processes will use ~6GB of memory.  By limiting ourselves to 9 processes, we should safely fit within the amount of CPU memory allocated to the job (allowing for some overhead for the driver process and the FITS writer processes). Based on performance, you might want to play with the number of FITS writing threads (the number after ``--photometry-phrosty-nwrite``); assume that each FITS writer process will use ~1GB of memory.

.. (TODO: investigate how much they really use; get memory usage down.)

**Make sure expected directories exist**: If you look at the batch script, you'll see a number of ``--mount`` flags that bind-mount directories inside the container.  From the location where you submit your job, all of the ``source=`` part of those ``--mount`` directives must be available.  For the demo, you will need to create the following directories underneath where you plan to submit the script::

  mkdir -p lc_out_dir
  mkdir -p dia_out_dir
  mkdir -p $SCRATCH/phrosty_temp

**Submitting your job**: Once you are satisfied with your job script, submit it with::

  sbatch phrosty/examples/perlmutter/20172782_slurm_demo.sh

(Replace the argument with the actual name of your script.  This example assumes that your current working directory is the parent directory of your phrosty checkout.)  If all is well, you should see an output something like::

  Submitted batch job 35680404

That number is the job id of your job.  If you see other things, they are probably error messages, and you need to fix what went wrong.

**Monitoring your job**: If you run::

  squeue --me

you will see all jobs you have submitted that are either pending or still running.  In the ``ST`` (short for "state") column, if you see ``PD``, it means your job is still pending, and hasn't started yet.  If you see ``R``, it means your job is running; in this case, the ``TIME`` column will tell you how long your job has been running.  If you see ``CG``, it means your job has recently finished (either successfully, or with an error), and the system is currently cleaning it up.  If you see nothing, it means either that your job failed to submit (in which case you should have gotten an error message after your ``sbatch`` command above), or that it's finished.  ("Finished" may mean "exited right away with an error".)  Look at your output file to see what happened.

While the job is running, you can look at the output file to see how far it's gone and how it's doing.  (This is the file you specified on the ``#SBATCH --output`` line of your slurm script)

If you want to see the status of jobs that have completed, there are a few jobs you can run; try each of::

  scontrol show job <jobid>
  sacct -j <jobid>
  sacct -j <jobid> -o jobid,jobname,maxvmsize,reqmem,cputime --units=G
  seff <jobid>

(For more things you can pass to ``sacct``, see `its documentation <https://slurm.schedmd.com/sacct.html>`_.)  For all of those, ``<jobid>`` is the ID of your job on the slurm system.  While the job is still running you can see that job id in the left column of the output of ``squeue --me``.  After your job is over, you can look at the output file.  Assuming you used the example slurm script from this directory, you should see the jobid near the top of the output file.

**Checking job results:** Look at your output file.  The last line should be something like::

  [2025-02-10 15:43:32 - phrosty - INFO] Results saved to /lc_out_dir/data/20172782/40753b1b-9248-4e58-a625-a9354dac18aa_R062.pq

and, ideally, there should be no lines anywhere in the file with ``ERROR`` near the beginning of the log message.

Note that ``/lc_out_dir/...`` is the absolute path *inside* the container; it maps to ``lc_out_dir/...`` underneath your working directory where you ran ``sbatch``.  You will find the lightcurve in that ``.pq`` file.  There will also be a number of files written to the ``dia_out_dir/<oid>`` directory, where ``<oid>`` is what you passed to ``--oid``.


Running on a HPC system that uses apptainer/singularity
=======================================================

Everything below assumes that the apptainer/singularity executable is named ``apptainer``.  That's the newer name; the older name was singularity.  If your system doesn't have ``apptainer``, try running ``singularity`` in its place.

Set up the environment
^^^^^^^^^^^^^^^^^^^^^^

You need to import the roman SNPIT docker environment into singularity.  First, cd to a directory that will be fast to read or write to (this may be a scratch partition or some such on your cluster) and run::

  apptainer pull docker://rknop/roman-snpit-env:cuda-dev

(You can also try pulling from ``registry.nersc.gov``, but to do that you'll have to figure out how to log into the repository with ``apptainer``; try something like ``apptainer remote login --username <yourusername> docker://registry.nersc.gov``.)

That will take a long time.  When it's done, there should be a file::

  roman-snpit-env_cuda-dev.sif

Pick a directory to work in; I will henceforth call this your "parent" directory.  Make some necessary directories here::

  mkdir -p phrosty_temp
  mkdir -p dia_out_dir
  mkdir -p lc_out_dir
  mkdir -p ou2024_images

Copy the data
^^^^^^^^^^^^^

This example assumes you're just going to use the data available in ``photometry_test_data``.  Pull it down with::

  git clone https://github.com/Roman-Supernova-PIT/photometry_test_data

If you want to run on more than the images that are there, figure out which images you're going to run on.  Look at the ``.csv`` files you'll be feeding to phrosty.  For all of the images in those files, copy the data file from the host system to ``ou2024_images`` (preserving the relative path that's in the ``.csv`` files.)  On Perlmutter, you can find the files underneath::

  /dvs_ro/cfs/cdirs/lsst/shared/external/roman-desc-sims/Roman_data/RomanTDS/images/simple_model/


Check out the code
^^^^^^^^^^^^^^^^^^

In a directory which I will henceforth call your "parent" directory, get a copy of phrosty::

  git clone https://github.com/Roman-Supernova-PIT/phrosty.git

Run the container
^^^^^^^^^^^^^^^^^

Do::

  apptainer shell --nv \
    --bind $PWD:/home \
    --bind $PWD/photometry_test_data:/photometry_test_data \
    --bind $PWD/dia_out_dir:/dia_out_dir \
    --bind $PWD/lc_out_dir:/lc_out_dir \
    --bind $PWD/phrosty_temp:/phrosty_temp \
    --env LD_LIBRARY_PATH=/usr/lib64:/usr/lib/x86_64-linux-gnu:/usr/local/cuda/lib64:/usr/local/cuda/lib64/stubs \
    --env PYTHONPATH=/roman_imsim \
    --env OPENBLAS_NUM_THREADS=1 \
    --env MKL_NUM_THREADS=1 \
    --env NUMEXPR_NUM_THREADS=1 \
    --env OMP_NUM_THREADS=1 \
    --env VECLIB_MAXIMUM_THREADS=1 \
    --env TERM=xterm \
    roman-snpit-env_cuda-dev.sif


If you ran the ``apptainer pull`` command above in a different place from where you are now, replace ``roman-snpit-env_cuda-dev.sif`` above with the full path to that ``.sif`` file.

Phrosty Functionality
=====================

Command line arguments, explained
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Let's break down a command you were instructed to use earlier. Recall::

  SNPIT_CONFIG=packages/phrosty/phrosty_config_default.yaml python packages/phrosty/phrosty/pipeline.py \
        --oid 11 \
        -oc manual \
        -b J129 \
        -r 9.366435 \
        -d -43.958825 \
        -ic manual_rdm \
        --base-path /mnt/roman-science-east-2/snpit/snana+romanisim+romancal/ \
        -t packages/phrosty/phrosty/tests/11_instances_templates_1.csv \
        -s packages/phrosty/phrosty/tests/11_instances_science_2.csv

Arg-by-arg:

* ``SNPIT_CONFIG`` points to your config file.
* ``--oid`` stands for "object ID". It is read as a string; its meaning depends on the object collection (e.g. an integer catalog ID for ``ou2024``, or any name, such as a UUID, for ``manual``).
* ``-oc`` stands for "object collection". This is also a `snappl thing <https://github.com/Roman-Supernova-PIT/snappl>`__. Your options are ``ou2024`` (OpenUniverse 2024 SN Ia catalog), ``manual`` (any object you want),  ``snpitdb`` (SN PIT only).
* ``-b`` stands for "band". This will be any one of: R062, Z087, Y106, J129, H158, F184, or K213.
* ``-r`` is the RA of your object.
* ``-d`` is the Dec of your object.
* ``-ic`` stands for "image collection". This is a `snappl thing <https://github.com/Roman-Supernova-PIT/snappl>`__. Your options are ``ou2024`` (OpenUniverse 2024 images), ``manual_fits`` (your chosen input FITS image), ``manual_rdm`` (your chosen input ASDF image), or ``snpitdb`` (SN PIT only).
* ``--base-path`` is the top-level folder where your images are located. This must be provided if you are using ``-ic manual`` (which, if you're not in the SN PIT, you probably are).
* ``-t`` is for "templates". This is your list of image templates. You can have multiple templates listed for multiple rounds of single-epoch subtractions.
* ``-s`` is for "science". This is a list of images that contain your SN (science object).
* ``--backend`` changes if you run SFFT with a cupy (GPU) or numpy (CPU) backend. Acceptable arguments are ``cupy``, ``cp``, ``numpy``, and ``np``. Default is ``numpy``.

To briefly elaborate on the "image collection" and "object collection"--this can be confusing. The image collection describes the images, and the object collection describes the objects of interest in the images. For example, if you used ``ou2024`` for both ``ic`` and ``oc``, you would be doing analysis on an SN Ia in the OpenUniverse 2024 FITS images. However, if you set ``-ic ou2024`` and ``-oc manual``, that would enable you to run the pipeline on any object you wanted in the OpenUniverse2024 images as long as you specified its RA and Dec.

Config file settings
^^^^^^^^^^^^^^^^^^^^

``phrosty`` running settings:

* ``photometry.phrosty.nprocs`` is the number of computation processes. e.g., if you do ``nprocs: 3``, you will have 3 parallel sky subtraction processes going on. This does not apply to the GPU-based portion of the code, which is always serial, even if you use the numpy backend.
* ``photometry.phrosty.nwrite`` is the number of file writing processes.
* ``photometry.phrosty.catchfailures`` toggles catching failures. If ``true``, an image or science/template pair that fails is skipped and recorded in ``Pipeline.failures``, and the run goes on without it. If ``false``, the run crashes at the first failure. The default is ``true``. On the command line, ``--no-photometry-phrosty-catchfailures`` sets ``catchfailures`` to ``false``.
* ``photometry.phrosty.mem_trace`` toggles logging the main process's CPU memory (current and peak RSS) after each pipeline step. Current RSS is only available on Linux; elsewhere only the peak is logged. Memory used by pool worker processes and GPU memory are not included.
* ``photometry.phrosty.verbose`` toggles verbose stdout.
* ``photometry.phrosty.keep_intermediate`` toggles keeping certain intermediate files instead of automatically deleting them at the end of the run.
* ``photometry.phrosty.remove_temp_dir`` toggles removing or keeping the temporary directory at the end of the run. If ``true``, the run's own subdirectory of ``system.paths.temp_dir`` (sky-subtracted images and detection masks, a few hundred MB per image) is deleted when the run ends or when it fails. Set ``remove_temp_dir`` to ``false`` to keep these files for debugging. The default is ``true``.

``SFFT`` settings:

* ``photometry.phrosty.sfft.kerpolyorder`` is the polynomial order of the spatial variation of the matching kernel (SFFT's ``KerPolyOrder``).
* ``photometry.phrosty.sfft.sfft_kwargs`` is a dictionary of keyword arguments passed to SFFT's ``SpaceSFFT_Flow``. For example, we recommend using ``{GKerHW: 2}``, which indicates a matching kernel half-width of 2 pixels. Note that SFFT's own default half-width is 9 pixels. ``sfft_kwargs`` is optional. Note that ``sfft_kwargs`` does not set the arguments that ``phrosty`` sets itself: the images, headers, PSFs and sky RMS values, ``KerPolyOrder`` (use ``kerpolyorder`` above) and ``BACKEND_4SUBTRACT`` (use ``--backend``).
* ``photometry.phrosty.sfft.satmask_radius`` is how far, in pixels, saturated (non-linear) pixels are grown before they are left out of the matching-kernel fit. The default is 21, about the PSF stamp half-width plus the kernel half-width. SFFT fits the kernel by least squares, so the brightest stars dominate it, and their saturated cores are flagged and interpolated over; after the cross-convolution with the PSF, the damage spreads into their wings and can bias the kernel. A smaller radius (``phrosty`` used 5 before this was a setting) leaves those wings in the fit.
* ``photometry.phrosty.sfft.mask_dq_cores`` toggles also leaving the DQ-flagged (interpolated) pixels of bright sources out of the kernel fit. The default is ``true``.
* ``photometry.phrosty.sfft.mask_dq_cores_nsig``: with ``mask_dq_cores``, a DQ-flagged pixel counts as part of a bright source if it is brighter than this many times the sky RMS. The default is 20.
* ``photometry.phrosty.sfft.nonlinear_threshold``: pixels of the sky-subtracted image brighter than this, in the image's units (DN/s), count as non-linear. They are grown by ``satmask_radius`` and left out of the matching-kernel fit. The default is 1000 (``phrosty`` used 1000 before this was a setting). If the config doesn't have this setting, ``phrosty`` uses 1000 and logs a warning. Because ``satmask_radius`` is larger than ``footprint_radius``, a source with any pixel above this threshold is left out of the fit completely. On images whose detected sources are all that bright, such as some simulated images, nothing is left to fit the kernel on; raise the threshold for such images.
* ``photometry.phrosty.sfft.footprint_radius`` is the radius, in pixels, by which each detected source is grown to make the mask of pixels the matching kernel is fit on. The default is 10 (``phrosty`` used 10 before this was a setting). If the config doesn't have this setting, ``phrosty`` uses 10 and logs a warning.

The other SFFT settings will be elaborated on at a later date. Sorry.

PSF settings:

* ``photometry.phrosty.psf.type`` defines the type of PSF that you will be using. The default is "gaussian". Currently accepted: ``gaussian``, ``A25ePSF``, ``ou24PSF``, ``ou24PSF_photonshoot``, and ``STPSF``.
* ``photometry.phrosty.psf.params`` sets parameters depending on the type of PSF you are using. It is in Python dictionary format. It is optional: if it is left out (or empty), no extra parameters are passed, the same as ``{}``. See ``phrosty/phrosty_config_default.yaml`` for an example. The accepted parameters are:

  * ``gaussian``: All parameters are optional. ``sigmax``, ``sigmay``, ``theta``
  * ``A25ePSF``: There are none. Leave an empty dictionary, ``{}``, or leave ``params`` out.
  * ``ou24PSF``: All parameters are optional. ``sed``, ``config_file``, ``stamp_size``.
  * ``ou24PSF_photonshoot``: All parameters are optional. ``sed``, ``config_file``, ``stamp_size``.
  * ``STPSF``: All parameters are optional. ``sed``, ``stamp_size``.

* ``photometry.phrosty.psf.phase_correct`` toggles phase-corrected PSF photometry. The default is ``true``. An object is rarely at the center of a pixel, and the Roman Space Telescope's pixels undersample its PSF, so shifting a PSF model made for the pixel center to the object's position biases the measured flux by an amount that depends on where in the pixel the object is. With ``phase_correct``, ``phrosty`` renders the science PSF at the object's sub-pixel position, cross-convolves it with the template PSF and applies the same decorrelation as to the difference image, and fits that model centered on the pixel holding the object. The photometry is then done on the full difference image instead of the stamp. With ``false``, ``phrosty`` fits the decorrelated PSF made for the pixel center, shifted to the object's position.
* ``photometry.phrosty.psf.aperture_radius`` is the radius, in pixels, of the aperture used for aperture photometry on the final decorrelated difference image. The associated flux is in the ``aperture_flux`` and ``inst_aperture_flux`` columns of the light curve, and it is also used as the initial flux for the PSF fit. The default is 3.

DQ flag settings:

Each pixel of a Roman Space Telescope image carries data quality (DQ) flags. ``phrosty`` counts a pixel as bad if it carries any DQ flag except those in ``photometry.phrosty.dq.ignore_flags``. Before subtraction, each bad pixel (and each NaN pixel) of the science and template images is filled with the value of its nearest good pixel, in the image and in its noise. Bad pixels also decide which stars are left out of the zeropoint check and the subtraction health check, and, with ``photometry.phrosty.sfft.mask_dq_cores``, which pixels are left out of the kernel fit.

Filling throws away the pixel's measured value. On the core of the transient, the nearest good pixels are in the wings, so filling removes light from the transient before subtraction, and its flux reads low. Nothing in the photometry itself can see this, so the light curve records the DQ flags at the object (see the ``sci_`` and ``templ_`` flag columns and ``dq_flag`` below).

* ``photometry.phrosty.dq.ignore_flags`` is the list of DQ flag names (from ``roman_datamodels.dqflags.pixel``) that do *not* make a pixel bad. Every other flag does. The default is ``[WARM, LOW_QE, PERSISTENCE, JUMP_DET, UNRELIABLE_SLOPE]``. This is the list that ``sidecar`` uses, plus ``UNRELIABLE_SLOPE``: on Roman Space Telescope data, fixed patches of ``UNRELIABLE_SLOPE`` pixels can hold normal data, and filling them on a transient's core loses its flux (see `issue #246 <https://github.com/Roman-Supernova-PIT/phrosty/issues/246>`__). Recent ``romancal`` versions can also set ``JUMP_DET`` on the cores of moderately bright sources. ``phrosty`` used only ``[WARM, LOW_QE]`` before this was a setting. A name that isn't a DQ flag is skipped, with a warning in the log.
* ``photometry.phrosty.dq.flag_radius`` is the radius, in pixels, of the circle around the object in which the DQ flags are summarized for the light curve. The default is 3, the same as ``sidecar`` and as the default ``photometry.phrosty.psf.aperture_radius``. A pixel is in the circle if its center is. Near the edge of an image, only the part of the circle on the image counts.
* ``photometry.phrosty.dq.flag_npix_max``: ``dq_flag`` is set when the science or the template image has more than ``flag_npix_max`` bad pixels in that circle. The default is 0, which is the same cut that ``sidecar`` uses to reject detections.

Zeropoint settings:

``phrosty`` can calibrate its photometry to a given reference image. It finds isolated, unsaturated, DQ-clean stars on every image (see the star selection settings below), measures their fluxes in an aperture with an aperture correction, and matches them on the sky to the stars of an image that is already calibrated. The first science image is the reference; an image that doesn't overlap it enough is tied through another image that is already calibrated. The ratio of a star's fluxes on two images, with their header zeropoints, gives the correction to the header zeropoint. The corrections are then shifted so that their median over the science images is 0, so the header zeropoints together still set the absolute scale.

* ``photometry.phrosty.zeropoint.star_check`` toggles the check. The default is ``true``. The results go in the ``zpt_header``, ``dzp_star``, ``n_zp_stars`` and ``zp_flag`` columns of the light curve (see below).
* ``photometry.phrosty.zeropoint.star_calibrate`` toggles using the corrected zeropoint for the light curve's ``inst_zpt``, which is the zeropoint used to convert the fluxes to nJy (see the light-curve columns below). ``True`` means that the corrected zeropoint based on stars will be used. The default is ``false``, which uses the header zeropoint.
* ``photometry.phrosty.zeropoint.flag_mag`` sets ``zp_flag`` for an exposure whose correction is larger than this, in magnitudes. The default is 0.03.
* ``photometry.phrosty.zeropoint.edge_border``: stars closer than this many pixels to the image edge are left out. The default is 30.
* ``photometry.phrosty.zeropoint.dq_halfwidth``: stars with a DQ-flagged pixel within this many pixels of their center (a square box) are left out. The default is 5.
* ``photometry.phrosty.zeropoint.sky_annulus`` is the inner and outer radius, in pixels, of the sky annulus. The default is ``[12, 20]``.
* ``photometry.phrosty.zeropoint.aperture_radius`` is the radius, in pixels, of the flux aperture. The default is 4.
* ``photometry.phrosty.zeropoint.aperture_corr_radius`` is the radius, in pixels, of the larger aperture used for the aperture correction (which is the median ratio of the fluxes in the two apertures). The default is 8.
* ``photometry.phrosty.zeropoint.nstars_max`` is the maximum number of stars used per image for zeropointing. The default is ``null``, which uses all the usable stars.
* ``photometry.phrosty.zeropoint.match_radius_arcsec``: the maximum distance between two stars on two different images for matching, in arcseconds. The default is 0.25.
* ``photometry.phrosty.zeropoint.nmatch_min`` is the fewest matched stars needed to tie two images. An image with fewer gets ``zp_flag``. The default is 8.
* ``photometry.phrosty.zeropoint.ratio_clip``: matched flux ratios whose natural log is further than this from that of the median are left out. The default is 0.15.

If an image's stars can't be measured, that image gets no correction and gets ``zp_flag``, but it still goes on to subtraction and photometry. If ``photometry.phrosty.catchfailures`` is ``true`` (default), the failure is recorded; if it is ``false``, ``phrosty`` stops.

Subtraction health check settings:

After each subtraction, ``phrosty`` can check it against isolated, unsaturated stars. If the subtraction is good, the ratio of a star's science and template fluxes should equal the sum of the matching kernel, and the star should leave almost nothing in the difference image. The check uses SFFT's own cross-convolved science and template images and the difference image before decorrelation. Stars with DQ-flagged pixels near their center in either image are left out.

* ``photometry.phrosty.diagnostics.health_check`` toggles the check. The default is ``true``. The results go in the ``kernel_sum``, ``star_ratio``, ``star_resid`` and ``n_check_stars`` columns of the light curve (see below). If the check fails, that science/template pair gets no photometry, like a failure in any other subtraction step; if ``photometry.phrosty.catchfailures`` is ``true`` (default), the failure is recorded.
* ``photometry.phrosty.diagnostics.edge_border``: stars closer than this many pixels to the image edge are left out. The default is 40.
* ``photometry.phrosty.diagnostics.coverage_halfwidth``: stars without template coverage within this many pixels of their center (a square box) are left out. The default is 12.
* ``photometry.phrosty.diagnostics.dq_halfwidth``: stars with a DQ-flagged pixel within this many pixels of their center (a square box), in either image, are left out. The default is 4.
* ``photometry.phrosty.diagnostics.sky_annulus`` is the inner and outer radius, in pixels, of the sky annulus. The default is ``[15, 25]``.
* ``photometry.phrosty.diagnostics.sky_npix_min``: with no more than this many sky pixels, the sky is taken as 0. The default is 20.
* ``photometry.phrosty.diagnostics.aperture_radius`` is the radius, in pixels, of the flux aperture. The default is 5.
* ``photometry.phrosty.diagnostics.nstars_max`` is the most stars used per science/template pair, brightest first. The default is 80.

Star selection settings:

These choose the stars for both the zeropoint check and the subtraction health check.

* ``photometry.phrosty.star_selection.detect_threshold_nsig`` is the detection threshold, in units of the background standard deviation. The default is 30.
* ``photometry.phrosty.star_selection.saturation_max``: stars with a higher peak are left out, as they may be non-linear. The default is 500.
* ``photometry.phrosty.star_selection.bright_enough``: a star is used only if its aperture flux is more than this many background standard deviations. The default is 50.
* ``photometry.phrosty.star_selection.nstars_min`` is the fewest usable stars needed for a result. With fewer, an image gets no zeropoint correction, and the health check's ``star_ratio`` and ``star_resid`` are NaN. The default is 5.
* ``photometry.phrosty.star_selection.isolation_radius``: stars with another star closer than this, in pixels, are left out. The default is 15.
* ``photometry.phrosty.star_selection.bkg_stats_border``, ``bkg_stats_step`` and ``bkg_stats_sigma``: the background is estimated from the middle of the image, leaving out ``bkg_stats_border`` (a fraction) of each side and using every ``bkg_stats_step``-th pixel, sigma-clipped at ``bkg_stats_sigma``. The defaults are 0.125, 4 and 3.

DAOStarFinder settings:

* ``photometry.phrosty.daostarfinder`` is a dictionary of keyword arguments for photutils' `DAOStarFinder <https://photutils.readthedocs.io/en/stable/api/photutils.detection.DAOStarFinder.html>`__, which finds the stars. The defaults are ``fwhm: 2.0``, ``sharpness_range: [0.2, 1.0]``, ``roundness_range: [-0.5, 0.5]`` and ``exclude_border: true``. ``phrosty`` needs photutils 3.0 or newer, which has these argument names. Don't set ``threshold`` here; it is ``star_selection.detect_threshold_nsig`` times the background standard deviation.

Input lists for science and template images
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This applies to the command line args ``-t`` and ``-s``. If you look in ``phrosty/phrosty/tests/11_instances_science_2.csv``, you will find a table with columns ``path observation_id sca mjd band`` where the delimiter is a space (it is the same for the corresponding template image list csv). The input lists of files must have this format.

Note that the "path" column contains relative paths. If you are using ``-ic manual``, the paths in this column are relative to ``--base-path``. If the paths are wrong, ``phrosty`` won't work at all.

It is less critical that ``observation_id``, ``sca``, ``mjd``, and ``band`` are correct *unless* you are retrieving a variable PSF of some kind. ``phrosty`` will still run if these are wrong, but your results will likely be bad.

* If the PSF is position-dependent, then ``sca`` matters.
* If the PSF is filter/color-dependent, then ``band`` matters.
* If the PSF is time-dependent (which doesn't exist right now, and we can only hope never happens), then in this hypothetical painful future, ``observation_id`` and ``mjd`` will matter. For now, if you mess these up, plotting light curves and bookkeeping will be painful.

And yes, for now, you need to generate your own input files. Sorry.

Reading the output file
^^^^^^^^^^^^^^^^^^^^^^^

The output files, which will be named like ``[observation_id]/[a bunch of random characters]_[band].pq``, are parquet files and can easily be read by doing:

.. code-block:: python

  from astropy.table import Table
  lc = Table.read('40753b1b-9248-4e58-a625-a9354dac18aa_R062.pq', format='parquet')

Each row is one science/template pair: the photometry of the object on the difference image made from that pair.

All images are brought to a common zeropoint of 31.4, so ``flux``, ``flux_err`` and ``aperture_flux`` are in nJy (nanojansky), the flux unit that LSST also uses, and can be compared directly between images. The conversion from the image's own units is ``flux_nJy = flux_DN/s * 10**( -0.4 * ( inst_zpt - 31.4 ) )``, where ``inst_zpt`` is the science image's zeropoint (see below). The same measurements on the image's own zeropoint, in DN/s, are kept in the ``inst_`` columns.

.. note::

   ``snappl``'s ``Lightcurve`` still labels the ``flux`` and ``flux_err`` columns with the unit ``count / s`` (DN/s), and the SN PIT light-curve definition gives that unit too. In ``phrosty``'s light curves these columns are in nJy whatever their unit label says; the DN/s values are in ``inst_flux`` and ``inst_flux_err``.

The columns in the output ``pq`` files are:

* ``mjd``: the MJD of the science image, in days.
* ``flux``: the flux of the object from PSF fitting on the difference image, at the object's position (forced photometry), in nJy. With ``photometry.phrosty.psf.phase_correct``, the fit uses the phase-corrected PSF on the full difference image; otherwise it uses the decorrelated PSF on the difference image stamp.
* ``flux_err``: the uncertainty on ``flux``, in nJy.
* ``zpt``: the zeropoint, so that the AB magnitude of the object is ``-2.5 log10( flux ) + zpt``. Because ``flux`` is in nJy, it is always 31.4. The science image's own zeropoint is in ``inst_zpt``.
* ``NEA``: the noise-equivalent area of the PSF, in pixels\ :sup:`2`. ``phrosty`` doesn't fill this in yet, so it is always NaN.
* ``sky_rms``: the median sky RMS of the science image from sky subtraction, in DN/s.
* ``observation_id``: the observation ID of the science image. ``snappl`` requires this name, so it has no ``sci_`` prefix; the template's is ``templ_observation_id``.
* ``sca``: the detector (SCA) of the science image. ``snappl`` requires this name, so it has no ``sci_`` prefix; the template's is ``templ_sca``.
* ``pix_x``, ``pix_y``: the position of the object on the science image, in pixels, counting from 0.
* ``sci_name``, ``templ_name``: the names of the science and template images.
* ``sci_id``, ``templ_id``: the IDs of the science and template images.
* ``templ_observation_id``: the observation ID of the template image.
* ``templ_sca``: the detector (SCA) of the template image.
* ``aperture_flux``: the flux of the object in an aperture of radius ``photometry.phrosty.psf.aperture_radius`` (3 pixels by default) on the difference image, after background subtraction, in nJy.
* ``mag``: the AB magnitude ``-2.5 log10( flux ) + zpt``, which is the same as ``inst_mag + inst_zpt``. It is NaN if ``flux`` is negative.
* ``mag_err``: the uncertainty on ``mag``. It is also the uncertainty on ``inst_mag``, because adding a zeropoint doesn't change the uncertainty of a magnitude.
* ``inst_flux``: the flux that the PSF fit returns, in DN/s, with no zeropoint applied. Toggling ``photometry.phrosty.zeropoint.star_calibrate`` doesn't change it. ``inst_zpt`` is the zeropoint that goes with it, and ``flux`` is ``inst_flux`` converted to nJy with that zeropoint.
* ``inst_flux_err``: the uncertainty on ``inst_flux``, in DN/s.
* ``inst_zpt``: the zeropoint of the science image at the object's position, so that the AB magnitude is ``-2.5 log10( inst_flux ) + inst_zpt``. It is the header zeropoint (``zpt_header``), plus ``dzp_star`` with ``photometry.phrosty.zeropoint.star_calibrate``. This is the zeropoint used to convert the fluxes to nJy.
* ``inst_aperture_flux``: the same measurement as ``aperture_flux``, in DN/s.
* ``inst_mag``: the instrumental magnitude ``-2.5 log10( inst_flux )``, without the zeropoint. It is NaN if ``inst_flux`` is negative.
* ``phase_correct``: whether this point was measured with the phase-corrected PSF (see ``photometry.phrosty.psf.phase_correct``). It is ``false`` if the setting is off, or if making that PSF failed.
* ``kernel_sum``: the sum of SFFT's matching kernel, the science/template photometric ratio that the subtraction used.
* ``star_ratio``: the median science/template flux ratio of the check stars. It should be close to ``kernel_sum``.
* ``star_resid``: the median difference/template flux ratio of the check stars. It should be close to 0.
* ``n_check_stars``: the number of stars the health check used.
* ``zpt_header``: the zeropoint from the science image's header, at the object's position.
* ``dzp_star``: the star-based correction to the header zeropoint, in magnitudes.
* ``n_zp_stars``: the number of stars the zeropoint correction is based on.
* ``zp_flag``: ``true`` if the correction is larger than ``photometry.phrosty.zeropoint.flag_mag``, if too few stars matched, or if the image couldn't be checked.
* ``sci_flags_center``: the DQ value of the science image pixel holding the object, a bitmask in which each bit is one DQ flag. That pixel is ``floor( pix_x + 0.5 )``, ``floor( pix_y + 0.5 )``, the same pixel that the PSF stamps are centered on.
* ``sci_flags_or``: the bitwise OR of the DQ values of the science image pixels within ``photometry.phrosty.dq.flag_radius`` of the object, a bitmask with the bit set for every DQ flag that appears there.
* ``sci_flags_npix_any``: the number of science image pixels in that circle with any DQ flag set.
* ``sci_flags_npix_bad``: the number of science image pixels in that circle that are bad (see ``photometry.phrosty.dq.ignore_flags``). These were filled before subtraction.
* ``sci_flags_npix``: the number of science image pixels in that circle. It is smaller than usual if the object is within ``flag_radius`` of the edge of the image.
* ``sci_npix_nonfinite``: the number of science image pixels in that circle whose data are not finite, or whose noise is not finite and positive. Pixels with NaN data were also filled before subtraction.
* ``templ_flags_center``, ``templ_flags_or``, ``templ_flags_npix_any``, ``templ_flags_npix_bad``, ``templ_flags_npix``, ``templ_npix_nonfinite``: the same for the template image, at the object's position on the template.
* ``dq_flag``: ``true`` if ``sci_flags_npix_bad`` or ``templ_flags_npix_bad`` is larger than ``photometry.phrosty.dq.flag_npix_max``, or if either image wasn't measured (i.e., its ``flags_npix`` is 0). The flag doesn't change ``success`` or the photometric measurements.
* ``success``: ``true`` if the photometry for this pair worked. If it is ``false``, the photometry columns are NaN.

The 12 DQ flag columns are integers: ``flags_center`` and ``flags_or`` are bitmasks, and the other four of each image are pixel counts. They are all 0 for an image that wasn't measured, because the object isn't on that image (pixel ``i`` covers ``i - 0.5`` to ``i + 0.5``, so the image covers -0.5 to its width - 0.5) or because its sky subtraction failed; ``flags_npix`` is 0 only then.

The health check columns (``kernel_sum``, ``star_ratio``, ``star_resid``) are NaN, and ``n_check_stars`` is 0, if ``photometry.phrosty.diagnostics.health_check`` is off. The zeropoint columns hold no correction (``dzp_star`` 0, ``n_zp_stars`` 0, ``zp_flag`` ``false``) if ``photometry.phrosty.zeropoint.star_check`` is off.

A note on running tests
=======================

In all environment set-ups, tests should be run from ``$RUNDIR/packages/phrosty``, with the following command::

  pytest -vs phrosty/tests

The tests always use their own config file, ``phrosty/tests/phrosty_test_config.yaml``, and ignore ``SNPIT_CONFIG``; do not point ``SNPIT_CONFIG`` at it to run ``phrosty`` yourself.  You still need ``SNPIT_DEFAULT_CONFIG`` set (see :ref:`phrosty-installation`), because the test config loads it first.

.. Running on OpenUniverse data
.. ----------------------------

.. Running on arbitrary images
.. ---------------------------

.. Using the A25 ePSFs
.. -------------------

.. SN PIT section
.. ==============

.. Using the database
.. ------------------
