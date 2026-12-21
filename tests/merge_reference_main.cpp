// Test-only adapter for historical poly-G and complexity regression fixtures.
#include <string_view>
int merge_main(int, char**);
int main(int argc, char** argv) {
    if (argc < 3 || std::string_view(argv[1]) != "merge" ||
        std::string_view(argv[2]) != "--legacy-merge") return 2;
    argv[2] = argv[1];
    return merge_main(argc - 2, argv + 2);
}
