# Lightfall IV

A 68-second orbit and descent around a Kerr black hole with a mass of one million Suns and a dimensionless spin of 0.95. Both editions use the same rendered frames and original score, *The Weight of a Second*.

The light follows numerical Kerr null geodesics. The matter consists of prescribed, differentially rotating, finite-volume emitters. This is a cinematic visualization with a kinematic model for the gas. It does not solve fluid or magnetohydrodynamic equations. The opening camera survey, time compression, color, synthetic sky and score are artistic choices.

## Start here

To check a single higher-order image, use only Python 3.

```bash
python one_ray.py
```

This independently propagates the ray through the center of marker C, given its position and Mino interval. It checks where the ray meets the orbiting particle. To solve for those detector positions and check all three paths from the stored particle records, run the numerical tests below.

## Build environment

Use a 64-bit Linux shell or WSL2. Extract into a directory you can write to, and run commands from the directory containing this README. Use a recent g++ with C++20 and OpenMP, Python 3.11 or newer, Bash, GNU coreutils and FFmpeg with libx264, AAC, FLAC and ffprobe. The Python dependencies are NumPy, SciPy, Pillow and Matplotlib. The tested versions are in results/tested_versions.txt. DM Sans and its license are in fonts. The formulas use the STIX fonts distributed with Matplotlib.

Example for a recent Debian or Ubuntu distribution, if the tools are missing.

```bash
sudo apt-get update
sudo apt-get install g++ python3 python3-venv ffmpeg
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

For the test environment's Python package versions use requirements-tested.txt. Native compilation uses the available CPU and SIMD instructions. The regular scalar fallback in medium.h is used where AVX2 is unavailable. The project makes no network requests during rendering. The machine used for these results exposed nine logical CPUs. No GPU was used. You may set OMP_NUM_THREADS to control throughput and RAM use. Use one render process per working directory.

Allow about 2 GiB of disk space for stills and 17 GiB free for a whole film including scratch files and an optional rebuild. The clean RGB stream alone occupies 12,690,432,000 bytes. Peak memory depends on thread count, FFmpeg and the platform. This production ran with about 9.7 GiB of system RAM.

## Reproduce the work

Each of the following is a separate entry point. The scripts use the current build's binary data and generated maps. Use a new directory when changing platforms or compiler flags.

```bash
# Solve photon paths, generate and audit all particles, compare to III,
# verify three light paths, and measure each with its emitter removed.
bash quickcheck.sh

# Optional control. An example in which foreground extinction is severe.
bash control.sh

# One 1920 × 1080 PPM in the clean grade. Indexing begins at 0.
bash still.sh 60
bash still.sh 2026

# Smaller preview of the disk transit.
bash still.sh 1500 576

# Full production including the educational edition, audio and trace.
bash render.sh
```

The first still builds the C++ units and caches if missing. The camera takes its sample at (frame + 0.5)/30. The default still is frame 60. The preview height must be at least 144 and divisible by 72. At the command line, `./render 400 450 1080 10` writes every tenth PPM in an inclusive range. `./render 60 60 1080 pipe` sends the RGB24 frame to standard output. Restore full resolution for check0060.ppm if experimenting with resized stills before using plate.py without a movie.

### Checkpoints

The render keeps picture.rgb and resume.json in the same directory. checkpoint.py appends 60 frames at a time, synchronizes the data, verifies the length and atomically replaces the checkpoint. A restarted job truncates an interrupted block to the last complete boundary. It checks SHA-256 for the executable, sky and volume. Run `bash render.sh` again after an interruption. If you have altered the physics, rebuild in a fresh directory. Do not copy the historical results/production.json to resume.json. No input caches or video frames are needed to start.

### Stages

| Command | Result |
|---|---|
| `bash prepare.sh` | Compile and create the particle catalog, optical volume and sky in a fresh directory. |
| `bash benchmark.sh` | Render full-size benchmark stills for frames 60, 410, 855, 1500, 1584, 1960 and 2026. Timings go to stderr. |
| `python checkpoint.py` | Render or resume the shared RGB master. |
| `python panels.py` | Typeset ten cues as separate transparent layers at four times linear resolution, then filter them down. |
| `python score.py` then `bash audio.sh` | Synthesize stereo float PCM, then quantize to 24-bit FLAC. |
| `bash quickcheck.sh` then `python plate.py` | Recreate the figure using picture.rgb or the full-size check0060.ppm. |
| `bash finish.sh` | Encode two high-profile H.264 MP4s using CRF 15.75, BT.709 limited-range YUV 4:2:0 and stereo AAC at a target of 288 kb/s. |
| `bash verify.sh` | Fully decode both movies and the FLAC. Verify timestamps, formats, sound and matching AAC data. |
| `bash rebuild.sh` | Create a separate clean engine build with no caches, compare its catalog, sky and volume, and compare seven images with the master and the decoded film. |
| `python post.py` | Extract authentic source fragments, add one_ray.py, check length and regenerate the Reddit text. |

To inspect just one overlay with a complete raw master after building the typesetter and letters executable, run

```bash
./letters 60 60 | ffmpeg -f rawvideo -video_size 1920x1080 -pixel_format rgb24 -i - -frames:v 1 caption.png
```

### Reproducibility

The C++ build command used by compile is equivalent to

```bash
g++ -std=c++20 -Ofast -march=native -ffast-math -fopenmp -fno-math-errno -funroll-loops render.cpp -o render
```

A fresh build of the production sources was used for the recorded comparisons. Hashes of uncompressed frames are the strongest same-system check. Different processors, compilers, math libraries, encoders or font engines can change bits. Fast math in particular permits reassociation. The archive stores the measured results separately so that re-running the tests leaves the reference data intact. The optional shell scripts work when launched with Bash even if ZIP extraction did not retain the execute bit.

## Where the physics lives

| Source | Role |
|---|---|
| kerr.h | Characteristic radii, local observer, conserved quantities, past light cone, conditioned Kerr equations and RK4. |
| camera.h | Survey path, local boosts, timelike rain orbit and regular horizon crossing. |
| clouds.h, seed.cpp, heating.h | Persistent cloud records, correlated light curves, Gaussian deposition, normalization and compact data. |
| baseline.h, calibration.cpp | The recovered III particle generator and the common optically thin normalization test. Used for diagnostics only. |
| beams.h, medium.h | Ray trajectories, time-delay reconstruction, co-rotating 3D sampling, radiative transfer and Doppler weighting. |
| render.cpp, film.h | Adaptive screen sampling, floating-point accumulation, optical filtering and highlight rolloff. |
| common.h, render.h, sky.cpp | Vectors, noise, camera curves, filtered equirectangular sky and procedural stars. |
| checks.cpp, audit.py | Metric, observer, invariant, convergence, limiting-case and full-catalog tests. |
| trace.cpp, independent.py, visibility.cpp | Solve a moving particle's image positions. Check them with a different Hamiltonian method and a removal test. |
| atlas.cpp, find3.py, search3.cpp | Optional search that selected three initial ray guesses for the displayed source. |
| score.py, sound.py, bells.py | Composition, voices, instruments, acoustic space and mastering. |
| panels.py, letters.cpp, plate.py | Educational typography, moving overlay layers and annotated detector diagram. |

See PHYSICS.md for the equations, coordinate conventions and approximations. The results directory includes the raw numerical tables and benchmarks. The original source recovered for III supplied its noise, backdrop, presentation code, grading approach, camera staging, music instruments and baseline generator. IV uses a new spinning geometry, observer, particle representation, volume renderer, calibrated coefficients, camera timing, composition and tests. The requested 95% match guided the art direction. No percentage of visual similarity was measured.

