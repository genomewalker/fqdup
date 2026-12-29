# Installation

This guide covers [fqdup v2.3.0](https://github.com/genomewalker/fqdup/releases/tag/v2.3.0)
with [libtaph 151c056](https://github.com/genomewalker/libtaph/tree/151c0564f34621c37c35951d426de1ce6ce39fad).
For another fqdup revision, use the commit recorded in its `LIBTAPH_PIN` file.

## Requirements

### Balanced Ends package

The default merger requires Linux x86-64, AVX2, POPCNT, the glibc loader,
Bash, Perl, awk and GNU core utilities. If you received a built package,
keep the whole `bin/` directory together. The versioned helper directory
must sit beside `fqdup`. The main executable needs its linked libraries.
From the unpacked package directory, verify the installation with

```bash
export PATH="$PWD/bin:$PATH"
fqdup merge --check
fqdup merge --version
```

The [merge guide](Merge.md) describes `balanced-ends fdffacffdcebf36f`. The CLI locates the merger
relative to `/proc/self/exe`. Keep `fqdup-balanced-fdffacffdcebf36f/`
beside the executable when copying an installation.

### Required for a source build

| Dependency | Version | Purpose |
|-----------|---------|---------|
| CMake | 3.15+ | Build and installation commands below |
| C++ compiler | GCC 7+ or Clang 5+ | C++17 |
| zlib | any | gzip I/O |
| xxHash | any | XXH3_64 hashing |

```bash
# Ubuntu / Debian
sudo apt-get install cmake g++ zlib1g-dev libxxhash-dev

# RHEL / Rocky Linux / CentOS
sudo yum install cmake gcc-c++ zlib-devel xxhash-devel

# conda on Linux
conda install -c conda-forge cmake cxx-compiler zlib xxhash
```

### Optional (performance)

| Library | Benefit | Notes |
|---------|---------|-------|
| htslib | Multi-threaded bgzf output compression | auto-detected; no flag needed |
| jemalloc | Better memory release to OS | auto-detected; no flag needed |

Decompression uses rapidgzip (built-in, parallel, no external dependency). Output
compression uses bgzf (htslib) when `--threads > 1` and htslib is detected,
otherwise standard zlib gzip.

```bash
# conda (recommended)
conda install -c bioconda htslib
conda install -c conda-forge jemalloc
```

---

## Build from source

The default CMake build compiles the CLI and packages the prebuilt
Linux x86-64 merger from `vendor/fqdup-balanced-named.tar.gz`. CMake
checks its SHA-256 before extraction. It does not rebuild the helper
binaries from `src/balanced/`.

Use a clean libtaph checkout at the commit in `LIBTAPH_PIN`. From the
fqdup repository root, replace the example path and run

```bash
cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_LIBTAPH=/path/to/libtaph
cmake --build build --target fqdup -j 4
cmake --install build --component fqdup --prefix "$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
fqdup merge --check
```

To fetch the pinned libtaph revision, replace the local libtaph option
with `-DFQDUP_ALLOW_REMOTE_LIBTAPH=ON`. If the archive is stored elsewhere,
add `-DFQDUP_BALANCED_ARCHIVE=/absolute/path/to/fqdup-balanced-named.tar.gz`.
The compatibility build (`-DFQDUP_BALANCED_ENDS=OFF`) selects the older
merger. Its options and outputs differ from this guide.

### Check what was detected

```bash
cmake -S . -B build 2>&1 | grep -E "htslib|jemalloc|xxhash|rapidgzip"
# Found xxhash: include=/usr/include lib=/usr/lib/libxxhash.so
# Found htslib: /usr/lib/libhts.so (bgzf multi-threaded output enabled)
# jemalloc not found - using system allocator
```

---

## Verify a source build

```bash
bash tests/smoke.sh "$PWD/build/fqdup"
# → OK: fqdup smoke test passed
```

The smoke test exercises `sort`, extension grouping, and `derep` on a synthetic
paired dataset and checks sorting order, deduplication, and representative
selection.

## First library

Follow the [shotgun and capture tutorial](Shotgun-and-capture.md) with your own
reads or download one of the two example libraries. Each example includes
counts you can check after merging and deduplication.

---

## Troubleshooting

### xxHash not found

```bash
# conda
conda install xxhash

# or point CMake to a manual install
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/xxhash
```

### htslib not found (optional)

htslib is optional, `fqdup` falls back to single-threaded zlib output without it.

```bash
conda install -c bioconda htslib

# if htslib is in a non-standard path
cmake -S . -B build -DCMAKE_PREFIX_PATH="$CONDA_PREFIX"
```

### CMake version too old

The project requires CMake 3.10. Use 3.15 or later for `cmake --install`.

```bash
conda install -c conda-forge cmake
```

### Compiler does not support C++17

GCC 7+ or Clang 5+ required:

```bash
conda install -c conda-forge cxx-compiler
export CXX=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++
cmake ..
```

[Next, work through a library](Shotgun-and-capture.md) · [Command reference](Usage.md)
