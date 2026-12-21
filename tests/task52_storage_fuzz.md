# Exact storage native fuzz targets

The standalone seeded fuzz targets exercise the actual production header and row codecs. They retain the exact source and seeds executed during current-main composition qualification; no parser assertion or input bound was reduced when importing them.

Build from the repository root (GCC13.2 was used for qualification):

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all tests/task52_header_storage_fuzz.cpp -o /tmp/fqdup-header-fuzz
/tmp/fqdup-header-fuzz
g++ -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -DC04_TEST_FAULTS -Isrc/merge_r8qkeep tests/task52_physical_rows_fuzz.cpp -o /tmp/fqdup-rows-fuzz
/tmp/fqdup-rows-fuzz
```

The header target also exposes LLVMFuzzerTestOneInput; define HEADER_STORAGE_LIBFUZZER when supplying a libFuzzer main. Its deterministic driver covers binary headers, round trips, cursor order,120 valid random trials and2000 malformed byte trials, with a4096-byte fuzz-input limit. The row target uses seed0xC04A20261025 and2048 trials, up to259 random rows, malformed metadata and operation depth4. Its test-only fault/allocation interface is enabled only for this target, not fqdup.

The CMake task52_storage_store test separately checks full header/ID/sequence/quality equality, canonical ordering, joins, physical edit addresses and fixed/zero/mixed lengths through65536. Component mutation qualification ran each declared fault three times. These are bounded native tests under the recorded compiler/standard-library/UBSan environment, not a machine proof or a performance claim.

Qualification preserved current main's removed SequenceView API. The default command's scientific parameters and README/dependency pins are unchanged by the storage patch. Memory gains measured on older frozen executable pairs and their rejected speed screen must not be relabelled as measurements of this source commit.
