using Test: Test
using TestItemRunner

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

@run_package_tests testset=testset_with_log verbose=true
