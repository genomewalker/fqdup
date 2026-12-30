# Installation

This guide covers [fqdup v2.3.0](https://github.com/genomewalker/fqdup/releases/tag/v2.3.0)
with [libtaph 151c056](https://github.com/genomewalker/libtaph/tree/151c0564f34621c37c35951d426de1ce6ce39fad).
For another fqdup revision, use the commit recorded in its `LIBTAPH_PIN` file.

## Requirements

### Merger requirements

The default merger runs on Linux x86-64 with AVX2, POPCNT and the glibc loader. It uses Bash, Perl, awk, grep and GNU core utilities. The host also needs the shared libraries linked to the executable.

If you already have `fqdup` on your path, [check the installation](#check-the-installation). To install v2.3.0 from scratch, choose the dependencies for your platform below, then [build from source](#build-from-source).

### Required for a source build

| Dependency | Version | Purpose |
|-----------|---------|---------|
| CMake | 3.15+ | Build and installation commands below |
| C++ compiler | C++17 with `std::filesystem` and support for the chosen `-march` | Compile the CLI |
| Git | Available on `PATH` | Check libtaph and fetch dependencies |
| zlib | Development headers and library | gzip I/O |
| zstd | Development headers and library | Compressed cluster blocks |
| xxHash | Must provide `XXH3_64bits` and `XXH3_128bits` | Sequence and representative fingerprints |

```bash
# Ubuntu / Debian
sudo apt-get install git cmake g++ zlib1g-dev libzstd-dev libxxhash-dev

# RHEL / Rocky Linux / CentOS
sudo yum install git cmake gcc-c++ zlib-devel libzstd-devel xxhash-devel

# conda on Linux
conda install -c conda-forge git cmake cxx-compiler zlib zstd xxhash
```

### Optional (performance)

| Library | Benefit | Notes |
|---------|---------|-------|
| ISA-L | Accelerated gzip input and output | Detected at configure time |
| htslib | Multithreaded BGZF output | Detected at configure time |
| jemalloc | Alternative memory allocator | Detected at configure time |

The shared FASTQ reader decompresses gzip input on one thread with ISA-L when available and zlib otherwise. Increasing the worker count does not parallelize that step. For compressed output the shared writer uses BGZF when htslib is available and the writer has multiple threads. Otherwise it uses ISA-L if available, then zlib.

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

CMake fetches flat_hash_map and BBHash from GitHub by default, even with a local libtaph checkout. The default compiler target is `x86-64-v3`. Check that the machine where you will run fqdup supports that target.

Start in a directory where you can create two sibling checkouts. The commands below select the libtaph commit recorded in `fqdup/LIBTAPH_PIN`. CMake checks that the checkout is clean and matches that commit.

```bash
git clone --branch v2.3.0 --depth 1 https://github.com/genomewalker/fqdup.git
git clone --no-checkout https://github.com/genomewalker/libtaph.git
git -C libtaph checkout --detach "$(cat fqdup/LIBTAPH_PIN)"
cd fqdup
cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_LIBTAPH="$PWD/../libtaph"
cmake --build build --target fqdup -j 4
cmake --install build --component fqdup --prefix "$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
```

To fetch the pinned libtaph revision, replace the local libtaph option
with `-DFQDUP_ALLOW_REMOTE_LIBTAPH=ON`. If the archive is stored elsewhere,
add `-DFQDUP_BALANCED_ARCHIVE=/absolute/path/to/fqdup-balanced-named.tar.gz`.
The compatibility build (`-DFQDUP_BALANCED_ENDS=OFF`) selects the older
merger. Its options and outputs differ from this guide.

### Check what was detected

Look for the library paths in the configuration output. A missing optional library changes which compression or allocation method the build can use.

```bash
cmake -S . -B build 2>&1 | grep -E "htslib|jemalloc|xxhash|ISA-L|zstd"
```

---

## Check the installation

```bash
fqdup merge --check
fqdup merge --version
```

For this release, look for `balanced-ends fdffacffdcebf36f`. If you move the installation, copy the entire `bin/` directory. The CLI uses `/proc/self/exe` to find `fqdup-balanced-fdffacffdcebf36f/` beside the executable.

## Verify a source build

Run the smoke test from the fqdup repository root.

```bash
bash tests/smoke.sh "$PWD/build/fqdup"
```

Look for the final message `fqdup smoke test passed`. The test checks sort order, extension grouping, representative selection and how `derep` handles reverse complements. It also checks that mismatched extension files fail.

## First library

Follow the [shotgun and capture tutorial](Shotgun-and-capture.md) with your own
reads or download one of the two example libraries. Each example includes
counts you can check after merging and deduplication.

---

## Troubleshooting

### xxHash not found

```bash
# conda
conda install -c conda-forge xxhash

# or point CMake to a manual install
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/xxhash
```

### htslib not found (optional)

Without htslib the shared writer compresses on one thread with ISA-L or zlib. Install htslib if compressed output limits throughput.

```bash
conda install -c bioconda htslib

# if htslib is in a non-standard path
cmake -S . -B build -DCMAKE_PREFIX_PATH="$CONDA_PREFIX"
```

### CMake version too old

Use CMake 3.15 or later for the configure, build and installation commands above.

```bash
conda install -c conda-forge cmake
```

### Compiler does not support C++17

Choose a C++17 compiler that supports `std::filesystem` and the selected CPU target. CMake caches the compiler path, so select the compiler before configuring a fresh build directory. This example uses a local libtaph checkout on Linux x86-64.

```bash
conda install -c conda-forge cxx-compiler
export CXX="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++"
cmake -S . -B build-new -DFETCHCONTENT_SOURCE_DIR_LIBTAPH=/path/to/libtaph
```

[Next, work through a library](Shotgun-and-capture.md) · [Command reference](Usage.md)
