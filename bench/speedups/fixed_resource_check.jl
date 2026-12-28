# Andrew Cakebread <acakebread@massivehadron.com>
# https://github.com/acakebread/Permuradix · https://massivehadron.com
# Run with --threads=1 --project=<checkout> against each revision.
# Each sample is a new estimate_cost call, with no precomputed inputs beyond
# the lattice, sites and requested selection. Allocation is cumulative.
using Enumlib

function measure_estimate(parent, k, volumes, concentration, label)
    sites = Sites(parent, collect(0:k-1))
    supercells = VolumeRange(volumes)
    estimate() = estimate_cost(parent, sites; supercells, concentration)
    expected = estimate()
    ms = Float64[]
    allocations = Int[]
    for _ in 1:5
        sample = @timed estimate()
        @assert sample.value == expected
        push!(ms, sample.time * 1000)
        push!(allocations, sample.bytes)
    end
    println(label, " count=", expected.total_count, " peak=", expected.peak_memory_bytes,
            " algorithm=", expected.chosen_algorithm, " partitions=", expected.partition_count,
            " median_ms=", round(sort(ms)[3], digits=3), " bytes=", sort(allocations)[3],
            " samples_ms=", round.(ms, digits=3))
end

println("Julia ", VERSION, ", ", Sys.CPU_NAME, ", threads = ", Threads.nthreads())
println(pathof(Enumlib))
fcc = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0])
for (k, n) in [(2,16), (2,18), (3,12)]
    measure_estimate(fcc, k, n:n, Concentration(fill(1//k, k)), "FCC k=$k n=$n")
end
measure_estimate(fcc, 2, 1:8, ConcentrationRange([(1//4, 3//4), (1//4, 3//4)]),
                 "FCC binary 1-8 x in 1/4..3/4")
measure_estimate(fcc, 2, 1:12, nothing, "FCC binary 1-12 unrestricted")
