# Installing fqdup on Linux

If fqdup is already installed, start with these three commands on the machine where you intend to run it.

```bash
fqdup --version
fqdup merge --version
fqdup merge --check
```

Why two versions? The main program reports the fqdup revision and the revision of [libtaph](https://github.com/genomewalker/libtaph), which supplies the damage models. The paired-end merger has its own executables. For fqdup 3.0.0 used in the [tutorial](Shotgun-and-capture.md) we have libtaph `151c056` and `balanced-ends 0dcc24c3782147a0`.

## Requirements

### Merger requirements

Use Linux x86-64 with the glibc loader. The packaged merger needs AVX2 and POPCNT. The default compiler target for the main program is `x86-64-v3`. Check the compute node as well as the machine you build on. You will need Bash, Perl, awk, grep and GNU core utilities.

### Required for a source build

Use CMake 3.15 or later for the installation commands below. The C++ compiler must support C++17, `std::filesystem` and the selected CPU target. We also need Git and the development files for zlib, zstd and xxHash. Check that xxHash provides both `XXH3_64bits` and `XXH3_128bits`.

Choose one of the following sets of packages.

```bash
# Ubuntu or Debian
sudo apt-get install git cmake g++ zlib1g-dev libzstd-dev libxxhash-dev

# Rocky Linux or RHEL with the development repositories enabled
sudo dnf install git cmake gcc-c++ zlib-devel libzstd-devel xxhash-devel

# An existing conda environment on Linux
conda install -c conda-forge git cmake cxx-compiler zlib zstd xxhash
```

ISA-L can speed up gzip compression and decompression. With htslib, the shared writer can use several threads for BGZF output. jemalloc is optional. See [performance](Performance.md#throughput-and-io) for the effect of compression.

## Build from source

Start from the fqdup source you want to build. If you already have the release sources in a directory called `fqdup`, skip the first command. The command below selects the release used in this tutorial.

```bash
git clone --branch v3.0.0 --depth 1 https://github.com/genomewalker/fqdup.git
```

From the directory containing `fqdup/`, get the corresponding libtaph revision.

```bash
git clone --no-checkout https://github.com/genomewalker/libtaph.git
git -C libtaph checkout --detach "$(cat fqdup/LIBTAPH_PIN)"
cd fqdup
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DFETCHCONTENT_SOURCE_DIR_LIBTAPH="$PWD/../libtaph"
cmake --build build --target fqdup -j 4
cmake --install build --component fqdup --prefix "$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
```

CMake checks the libtaph revision and requires a clean checkout. To let CMake fetch this revision, replace the local path option with `-DFQDUP_ALLOW_REMOTE_LIBTAPH=ON`. The default configuration also fetches flat_hash_map and BBHash from GitHub.

The build compiles the CLI and verifies the SHA-256 of `vendor/fqdup-balanced-named.tar.gz` before unpacking the precompiled merger. Editing `src/balanced/` alone will not change that executable. For an archive in a different directory use `-DFQDUP_BALANCED_ARCHIVE=/absolute/path/to/fqdup-balanced-named.tar.gz`.

### Check what was detected

Read the configure output for the compiler and libraries. To see the paths selected in an existing build, run

```bash
grep -Ei 'htslib|jemalloc|xxhash|isa.?l|zstd' build/CMakeCache.txt
```

## Check the installation

```bash
command -v fqdup
fqdup --version
fqdup merge --version
fqdup merge --check
```

The last command checks the merger package. Keep the directory `fqdup-balanced-0dcc24c3782147a0/` beside `fqdup` if you move the installation. The program locates it through `/proc/self/exe`. Copy the complete `bin/` directory.

## Verify a source build

From the root of the source tree run

```bash
bash tests/smoke.sh "$PWD/build/fqdup"
```

Look for `fqdup smoke test passed`. This exercises sorting, extension grouping, representative selection and reverse complements. It also checks that the program rejects mismatched extension files.

## Troubleshooting

| Symptom | What to check |
|---|---|
| CMake found an old xxHash | Check the header and library paths together. Pass `-DCMAKE_PREFIX_PATH=/path/to/prefix` when configuring a fresh build. |
| CMake selected a different compiler | Set `CXX` before configuring a new build directory. CMake caches the compiler path. |
| The command works on the login node only | Check CPU support with `lscpu`, the loader and shared libraries with `ldd "$(command -v fqdup)"`, then run `fqdup merge --check` on the compute node. |
| The merge options differ | Check the executable on `PATH` and `fqdup merge --version`. The compatibility build with `-DFQDUP_BALANCED_ENDS=OFF` uses a different merger. |

[Run the first library](Shotgun-and-capture.md) · [Command guide](Usage.md)
