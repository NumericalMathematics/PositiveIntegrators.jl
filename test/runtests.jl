using Test: Test
using TestItemRunner

# Print the name of each test item (and of the package and the file containing it) when
# it starts, so that the log of an aborted test run shows which test item was running.
function testset_with_log(description; kwargs...)
    println("Starting ", description)
    flush(stdout)
    return Test.DefaultTestSet(description; kwargs...)
end

@run_package_tests testset=testset_with_log verbose=true
