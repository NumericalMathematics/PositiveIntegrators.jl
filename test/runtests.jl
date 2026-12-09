using Test: Test
using TestItemRunner

# CI runs the test suite in parallel jobs, each running one group of test items in a
# separate process. The environment variable `POSITIVEINTEGRATORS_TEST` selects the
# group; its value is matched against the `tags` of each `@testitem`. The default
# `"all"` runs all test items.
const TEST_GROUPS = (:misc, :solvers_part1, :solvers_part2, :solvers_part3)
const POSITIVEINTEGRATORS_TEST = get(ENV, "POSITIVEINTEGRATORS_TEST", "all")
if !(POSITIVEINTEGRATORS_TEST == "all" || Symbol(POSITIVEINTEGRATORS_TEST) in TEST_GROUPS)
    error("Invalid value POSITIVEINTEGRATORS_TEST = \"$POSITIVEINTEGRATORS_TEST\"; " *
          "use \"all\" or one of $(string.(TEST_GROUPS))")
end

# Each test item must belong to exactly one group; otherwise, CI would skip it or run
# it twice. This is checked for all test items before any test item runs.
function testitem_filter(ti)
    groups = filter(in(TEST_GROUPS), ti.tags)
    if length(groups) != 1
        error("The test item \"$(ti.name)\" in $(ti.filename) must have exactly one of " *
              "the tags $TEST_GROUPS, but its tags are $(ti.tags)")
    end
    return POSITIVEINTEGRATORS_TEST == "all" ||
           only(groups) == Symbol(POSITIVEINTEGRATORS_TEST)
end

# Print the name of each test item (and of the package and the file containing it) when
# it starts, so that the log of an aborted test run shows which test item was running.
# The memory statistics (in MiB) show whether the test process runs out of memory.
function testset_with_log(description; kwargs...)
    println("Starting ", description,
            " (maxrss = ", Sys.maxrss() ÷ 2^20,
            " MiB, free = ", Sys.free_memory() ÷ 2^20,
            " MiB, total = ", Sys.total_memory() ÷ 2^20,
            " MiB, GC live = ", Base.gc_live_bytes() ÷ 2^20, " MiB)")
    flush(stdout)
    return Test.DefaultTestSet(description; kwargs...)
end

@run_package_tests filter=testitem_filter testset=testset_with_log verbose=true
