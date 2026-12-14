---
title: 'phrosty: A difference imaging pipeline for Roman'

tags:
  - Python
  - astronomy
  - Roman
  - difference imaging
  - space-based
  - supernova
  - cosmology
  - SN Ia
  - SNe Ia
  - GPU

authors:
  - name: Lauren N. Aldoroty
    orcid: 0000-0003-0183-451X
    corresponding: true
    affiliation: "1, 2"
  - name: Lei Hu
    orcid: 0000-0001-7201-1938
    affiliation: 3
  - name: Rob A. Knop
    orcid: 0000-0002-3803-1641
    affiliation: 4
  - name: Cole Meldorf
    orcid: 0000-0002-6920-1498
    affiliation: 5
  - name: Daniel Scolnic
    orcid: 0000-0002-4934-5849
    affiliation: 6
  - name: Shu Liu 
    affiliation: 7
  - name: W. Michael Wood-Vasey
    affiliation: 7
  - name: Marcus Manos
    orcid: 0009-0004-0015-2052
    affiliation: 8
  - name: Lucas Erlandson
    orcid: 0000-0003-4544-6148
    affiliation: 8
  - name: Rebekah Hounsell
    orcid: 0000-0002-0476-4206
    affiliation: "1, 2"
  - name: Ben Rose
    orcid: 0000-0002-1873-8973
    affiliation: 9
  - name: Masao Sako
    orcid: 0000-0003-2764-7093
    affiliation: 5
  - name: Michael Troxel
    orcid: 0000-0002-5622-5212
    affiliation: 6
  - name: The Roman Supernova Cosmology Project Infrastructure Team
    
affiliations:
 - name: University of Maryland, Baltimore County, Baltimore, MD 21250, USA
   index: 1
 - name: NASA Goddard Space Flight Center, Greenbelt, MD 20771, USA
   index: 2
 - name: Department of Physics, Carnegie Mellon University, Pittsburgh, PA 15213, USA
   index: 3
 - name: Lawrence Berkeley National Laboratory, 1 Cyclotron Road, MS 50B-4206, Berkeley, CA 94720, USA
   index: 4
 - name: Department of Physics and Astronomy, University of Pennsylvania, 209 South 33rd Street, Philadelphia, PA 19104, USA
   index: 5
 - name: Department of Physics, Duke University,  Durham, NC 27708, USA
   index: 6
 - name: University of Pittsburgh
   index: 7
 - name: NVIDIA, 2788 San Tomas Expressway, Santa Clara, CA 95051
   index: 8
 - name: Department of Physics and Astronomy, Baylor University, One Bear Place 97316, Waco, TX 76798-7316, USA
   index: 9
   
header-includes:
 - \usepackage{hyperref}
   
date: 13 August 2025
bibliography: paper.bib

---

# Summary
NASA’s Nancy Grace Roman Space Telescope (_Roman_) will provide an opportunity to study dark energy with unprecedented precision using several techniques, including measurements of Type Ia Supernovae (SNe Ia). Here, we present `phrosty` (PHotometry for ROman with SFFT for tYpe Ia supernovae): a difference imaging pipeline for measuring the brightness of transient point sources in the sky, primarily SNe Ia, using _Roman_ data. `phrosty` is written in Python. We implement a GPU-accelerated version of the Saccadic Fast Fourier Transform (SFFT) method for difference imaging. 

# Statement of need and state of the field

The Nancy Grace Roman Space Telescope (_Roman_) is NASA’s latest flagship mission, launched in August 2026. It is designed for wide-field near-infrared (NIR) observations [@spergel2013; @spergel2015; @akeson2019]. There will be several core community surveys that focus on different scientific goals; the High Latitude Time Domain Survey (HLTDS) is one such core survey and is optimized for transient astronomy, which is the study of astronomical objects that change over time. One of the survey's key goals is to collect data for a cosmological analysis with Type Ia Supernovae (SNe Ia). The core component of this survey will last two years, and have a cumulative 3792 hours of exposure time. The survey will yield an average of 241 files from imaging mode observations per day, which totals to approximately 0.4 TB of data [@rotacreport]. 

Cosmological studies with SNe Ia require extraction of SN Ia light curves from images. Difference imaging analysis (DIA) is a commonly-used technique in transient analysis (e.g., SNe Ia) that allows both transient detection and photometric measurements. Broadly, this method involves subtracting two images, one with a transient and a ``reference'' image without a transient, to isolate the object of interest. 

_Roman_ images pose several analytical challenges: (1) the large quantity of data that will be returned on a regular basis, and (2) the spatially-dependent nature of the image properties as a function of location on the detector [@aldoroty2025], which directly affects ease of (3) obtaining the required <1\% flux precision on SN Ia measurements. `phrosty` is a DIA and forced photometry pipeline that addresses these challenges. We integrate the saccadic fast fourier transform (SFFT) method for difference imaging analysis (DIA, [@sfft; @sfftjwst]), which uses a flexible delta basis function that can accommodate Roman’s spatially-varying point spread function (PSF). `phrosty` uses both GPU and CPU computation; this architecture has been carefully chosen to address the challenge of processing the large quantity of survey data within a reasonable amount of time. This software was built for use in the _Roman_ Supernova Project Infrastructure Team (SN PIT) pipeline, but was designed with community use as a priority. Because _Roman_ software is currently under development, there is no similar publicly available package that takes _Roman_ images as input and outputs light curves. We test our software using the @openuniverse simulations; a subsequent publication will detail the accuracy and precision of our methods, as well as demonstrate use on real data.

# Pipeline overview and software design

## Pipeline steps

\begin{figure}
   \centering
   \includegraphics[width=0.99\textwidth]{pipelinefigure.pdf}
   \caption{Visualization of pipeline steps using a sample image from the OpenUniverse simulations. Green outlines represent the science image, purple outlines represent the template image, and black outlines represent the difference image. The small inset green and purple squares in panel 1 represent 100 x 100 pixel cutouts.}
   \label{fig:pipeline}
\end{figure}

\begin{figure}
   \centering
   \includegraphics[width=0.5\textwidth]{20172782_lc.pdf}
   \caption{An example light curve, generated using the output of \texttt{phrosty}. Circles indicate measured output from \texttt{phrosty}, and solid lines are the known simulated light curve from OpenUniverse. The measurements are zeropointed to the simulated light curve, and a Gaussian PSF was used.}
   \label{fig:lc}
\end{figure}

Our pipeline steps are as follows, with "`[GPU]`" indicating a GPU-accelerated step (Figure \ref{fig:pipeline}):

1. The pipeline is called from the command line interface by the user. For example, 

```
SNPIT_CONFIG=phrosty_config_default.yaml python phrosty/pipeline.py \
  --oid 20172782 \
  -b F106 \
  --oc ou2024 \
  --ic ou2024 \
  -t phrosty/tests/20172782_instances_templates_1.csv \
  -s phrosty/tests/20172782_instances_science_2.csv
```

`SNPIT_CONFIG` is the location of a configuration file that offers extensive customization options, which are described in the official `phrosty` documentation. The inputs are: the ID number assigned to the object (`--oid`), the _Roman_ filter matching the data being processed (`-b`), the "object collection" associated with the input image (`--oc`),  the "image collection" associated with the input image (`--ic`), a list of template images (`-t`), and a list of science images (`-s`). 

2. Subtract the sky background and generate detection masks [@photutils] for one pair of science and template images. Retrieve appropriate PSFs. 
3. `[GPU]` Align the reference image, reference PSF, and reference detection mask to the science image. 
4. `[GPU]` Cross-convolve the template PSF with the science image, and the science PSF with the template. 
5. `[GPU]` Apply SFFT subtraction [@sfft] to the cross-convolved images to produce a difference image.
6. `[GPU]` Fit and apply the decorrelation kernel to the difference image. Also apply the decorrelation kernel to the science PSF and cross-convolved science image to obtain the correct PSF for fitting, and the correct image for deriving a zero point from field stars for photometry.
7. Fit the same PSF to the decorrelated difference image at the SN coordinates. 
8. Steps 2--7 are repeated for each science and template image pair. Light curve data are collated into a human- and machine-readable tabular parquet file for subsequent analysis. One output parquet file is generated for each command line call. Thus, each SN has a separate file for each filter's data that is processed. These tables are sufficient to plot the measured light curve of a SN (Figure \ref{fig:lc}). 

Steps 3--6 are part of the SFFT algorithm. The steps that are not GPU-accelerated, including file writing, are run in parallel processes on CPUs. The number of parallel processes is controlled by the user in the configuration file. 

## GPU acceleration and performance
\label{sec:gpu}
\begin{figure}
   \centering
   \includegraphics[width=0.99\textwidth]{codeprofiles.pdf}
   \caption{Run times gathered through NVIDIA Nsight Systems profiling for \texttt{phrosty} using the \texttt{cupy} backend, run on the NVIDIA Curiosity and NERSC Perlmutter clusters. Each profile shows the end-to-end processing of two OpenUniverse images containing SN 20172782 (Figure \ref{fig:lc}). Color bars represent functions in \texttt{phrosty}, including calls to external libraries. Shades of purple are always CPU processes; shades of orange and red may be GPU or CPU. Gray hatched areas are other computing processes. This profile excludes functionality from the \texttt{zeropoint} and \texttt{diagnostics} modules, and similarly excludes correcting the sub-pixel position of the PSF.}
   \label{fig:codeprofile}
\end{figure}

`phrosty` was developed in part during a hackathon hosted by NASA and Open Hackathons. During this time, `phrosty` developers, the SFFT developer [@sfft; @sfftjwst], and NVIDIA engineers began porting more of the original SFFT package to GPU using CUDA [@cuda]. The final version of SFFT used by `phrosty` carries out all matrix operations on GPU, and holds all data in-memory to minimize time spent on file I/O processes. In particular, substantial effort was focused on improving image alignment and resampling code. The NVIDIA Tools Extension SDK (NVTX) is incorporated throughout the pipeline in order to enable easy code profiling, which is a unique feature compared to similar software suites. Since the hackathon, the original SFFT software and algorithm have been substantially modified to improve performance on _Roman_ data and for compatibility with `phrosty` and other SN PIT infrastructure. This version of SFFT is publicly available at github.com/Roman-Supernova-PIT/sfft.

`phrosty` is able to run with either a CUDA (GPU) or `numpy` (CPU) backend. Figure \ref{fig:codeprofile} shows profile results from NVIDIA A100 GPUs with 40 GB memory at the National Energy Research Scientific Computing Center's (NERSC) Perlmutter supercomputer, as well as results from the NVIDIA DGX Cluster (Figure \ref{fig:codeprofile}), using one GPU. When subtracting full $4088 \times 4088$ images, each SN fully occupies its GPU's capacity. Thus, the number of SNe that can be run in parallel is equal to the number of GPUs available. It is possible to decrease the processed stamp size, in turn decreasing the required memory and computation time, down to a minimum size of $1000\times1000$ px and still obtain high-quality results. `phrosty` has run with its `numpy` backend on an Apple Silicon M5 Pro (64 GB RAM) chip and in an AWS EC2 environment. This occupies a minimum of 45 GB of memory.

We note that for the first time each GPU function is used (i.e., for the first image in a batch), there will be additional kernel compilation overhead time due to `cupy`'s just-in-time (JIT) compilation. Subsequent calls are substantially faster; see Figure  \ref{fig:codeprofile} for the run time of a two-image "light curve". Excluding file I/O, the rate-limiting steps are those that rely on external libraries: sky subtraction [@photutils], PSF model retrieval [@stpsf1; @stpsf2; @openuniverse], and photometry [@photutils]. All of these processes have been parallelized on CPU. Of these processes, PSF model retrieval is the most variable. In the case of cached models, the time to retrieve a PSF is dependent on file I/O. However, if a model must be generated from a process like photon shooting [@openuniverse], then the time to retrieve a PSF can be much longer. 

# Future development

`phrosty` will continue to be developed flexibly as _Roman_ infrastructure is added and evolves. Updated versions of `phrosty` will be announced in subsequent publications or releases. `phrosty` is capable of ingesting both the legacy FITS file format as well as _Roman_'s new ASDF file format [@asdf]. Further, it has been successfully tested on real _Roman_ data. However, all image outputs are FITS. Thus, later versions of `phrosty` will need to be made fully compatible with ASDF files. `phrosty` will also be kept up-to-date with the latest relevant calibration data from _Roman_. This includes, but is not limited to, the PSFs discussed in Section \ref{sec:gpu} as well as data quality flag treatment. These components of the analysis will be crucial in achieving the required $<1\%$ flux precision from PSF photometry.

The largest barrier to `phrosty`'s community accessibility is the computational resources it requires. Although it is fast (Figure \ref{fig:codeprofile}), the GPU backend uses nearly 40 GB of GPU memory for a single object because fast fourier transforms (FFTs) are inherently memory-intensive operations due to the large linear system it solves [@sfft]. Similarly, the `numpy` backend uses a minimum of 45 GB CPU memory. Thus, it requires access to expensive computing resources, which are not always available to the entire astronomical community, especially given the skyrocketing cost of hardware in light of the recent AI boom. Although we do not expect `phrosty` to ever require more resources than it demands in its current status, one of our priority goals for future development is to reduce `phrosty`'s memory consumption. 

# Research impact statement

`phrosty` is a critical part of the _Roman_ Supernova Project Infrastructure Team (SN PIT) pipeline, which will deliver data products to the astronomical community that enable Type Ia Supernova (SN Ia) cosmological analysis. `phrosty` light curves will be delivered directly to the scientific community for all SNe Ia discovered by the SN PIT, and will also feed into subsequent portions of the SN PIT pipeline for downstream analysis and data product development. Once more _Roman_ data are available, a future publication will feature `phrosty` light curves and demonstrate performance on real data. Given that `phrosty` is an early component of the SN PIT pipeline, publications focusing on later portions will use `phrosty` outputs in some capacity. 

# AI usage disclosure

Artificial intelligence (AI) was used to aid in the development of `phrosty` for debugging, restructuring, documentation updates, test writing, and some performance improvements. AI agents are heavily supervised during `phrosty` development, and follow the rules described in the CLAUDE.md file in the root `phrosty` directory. All results are human-vetted. All core analysis code is originally human-written, and the software was designed independently of AI agents. The bulk of the documentation is human-written. The text in this publication is fully human-written. The authors used Claude Opus 5.5.

# Acknowledgements

L. A. thanks Megan Sosey for the discussion about _Roman_ HLTDS data volume.

Funding for the Roman Supernova Project Infrastructure Team has been provided by NASA under contract to 80NSSC24M0023. This work is also supported by NASA under award number 80GSFC24M0006. M. T. was funded by NASA under JPL Contract Task 70-711320, ``Maximizing Science Exploitation of Simulated Cosmological Survey Data Across Surveys''.

This research used resources of the National Energy Research Scientific Computing Center, which is supported by the Office of Science of the U.S. Department of Energy using award number HEP-ERCAP32751.

This work was completed in part at the NASA Open Hackathon, part of the Open Hackathons program. The authors would like to acknowledge OpenACC-Standard.org for their support. The authors acknowledge and thank NVIDIA for their contributions.

# References
