# Unit tests

These tests call the functions of nibrary directly and compare the results with known values. They pass or fail on their own, so the output doesn't need to be read.

## Running the tests

Use a Debug build while developing. On Linux and macOS, Debug builds use AddressSanitizer, which also finds memory errors and (on Linux) all memory leaks.

```bash
cmake -B build-tests -DCMAKE_BUILD_TYPE=Debug -DBUILD_SHARED_LIBS=OFF -DBUILD_NATIVE=OFF -DBUILD_TESTS=ON
cmake --build build-tests --target nibrary_tests --parallel 4
cd build-tests && ctest --output-on-failure
```

The tests also work in Release builds. They are not built unless `BUILD_TESTS` is `ON`.

`ctest` runs each test suite separately. To run some of the tests only, use the program itself:

```bash
tests/nibrary_tests --list-test-cases
tests/nibrary_tests --test-suite=surface
tests/nibrary_tests --test-case="memory:*"
```

## Memory leaks

Leaks are checked in two ways:

1.  `checkNoLeak` runs a function several times and fails if each run leaves more memory behind. This works in all builds. Release builds only count what is allocated with `new`. Debug builds count everything. These tests have names that start with `memory:`.
2.  In Debug builds on Linux, a test suite fails if there is any leak when it ends, even if all of its checks passed.

## Known bugs

Tests with names that start with `BUG:` show bugs of nibrary that are not fixed yet. They are skipped, so that they don't hide new problems. To list and run them:

```bash
tests/nibrary_tests --no-skip --list-test-cases --test-case="BUG:*"
tests/nibrary_tests --no-skip --test-case="BUG: linear*"
```

After fixing a bug, remove `BUG: ` and `* doctest::skip()` from its test, so that it becomes a regular test.

## Adding tests

Add a `TEST_CASE` to one of the `test_*.cpp` files. New files are found automatically, but they need a `TEST_SUITE_BEGIN("name")` line at the beginning and a `TEST_SUITE_END()` line at the end. `helpers.h` has functions for making small images, surfaces and tractograms, and for temporary folders.

The tests use [doctest](https://github.com/doctest/doctest), which is in `external/doctest`.
