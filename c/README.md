# BPP initializer extension

This directory contains a local extension to [BPP](https://github.com/bpp/bpp), not the BPP source distribution. The supported upstream commit is [`4c48d9d96e9b64a6fb5755d57fe845832daf9853`](https://github.com/bpp/bpp/tree/4c48d9d96e9b64a6fb5755d57fe845832daf9853). The builder verifies the source hashes because the insertion points depend on that version.

## Build

Use Python 3.10+, Git, Make, and a C compiler supported by BPP. Run these commands from the portfolio repository root:

```sh
git clone https://github.com/bpp/bpp.git bpp-upstream
git -C bpp-upstream checkout 4c48d9d96e9b64a6fb5755d57fe845832daf9853
python3 c/build_initializer.py \
  --upstream-source bpp-upstream \
  --build-dir bpp-initializer-build
```

For an ARM64 system, add `--makefile Makefile.ARM64`. The build directory must not exist yet. The executable is written to `bpp-initializer-build/src/bpp`; the build also records a source diff, compilation log, and file hashes locally.

## Use

The extension is inactive unless `BPP_SHAPE_INIT_FILE` points to a text file. Each non-comment line has three fields:

```text
theta NODE_LABEL POSITIVE_VALUE
tau INTERNAL_NODE_LABEL POSITIVE_VALUE
```

These lines describe the format, not runnable values. Node labels must match the user's own model. Supply each active theta and each internal, non-mirror tau exactly once. Mirror ages are derived from their paired nodes. Shared-age constraints and parent-child age order must hold. Blank lines and whole-line `#` comments are accepted.

```sh
BPP_SHAPE_INIT_FILE=your-initial-values.txt \
  bpp-initializer-build/src/bpp --cfile your-analysis.ctl
```

This interface sets theta and tau starting values only; it does not set phi. All model and prior settings remain in the user's control file. No study control file or initialization file is distributed here.

## Attribution and license

BPP is developed by Tomas Flouri, Bruce Rannala, Ziheng Yang and contributors. Its source uses the GNU Affero General Public License, version 3 or later. The initializer extension and build helper in this directory are distributed under the same terms; see [LICENSE](LICENSE). These additions are not part of an official BPP release. The license does not apply to the research abstract.
