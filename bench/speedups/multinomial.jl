# Andrew Cakebread (Permuradix, https://massivehadron.com)
# Run this file with --project pointing to each Enumlib checkout in turn.
# Use the same Julia build, dependencies and thread count for both runs.
using Enumlib
using Random

function measure_batch(f, inputs, mults)
    total = 0
    for input in inputs
        total += f(input, mults)
    end
    return total
end

function per_call(f, inputs, mults; check_all=false)
    expected = measure_batch(f, inputs, mults)
    if check_all
        @assert expected == length(inputs)
    end
    bytes = @allocated measure_batch(f, inputs, mults)
    times = Float64[]
    for _ in 1:9
        start = time_ns()
        result = measure_batch(f, inputs, mults)
        elapsed = time_ns() - start
        @assert result == expected
        push!(times, elapsed / length(inputs))
    end
    return (ns = round(sort!(times)[5], digits=1), bytes = bytes / length(inputs))
end

function bench_codec(mults)
    rng = MersenneTwister(4416)
    original = Int8[i - 1 for i in eachindex(mults) for _ in 1:mults[i]]
    words = [shuffle(rng, original) for _ in 1:4096]
    ids = [multinomial_hash(word, mults) for word in words]
    @assert all(multinomial_unhash(id, mults) == word for (id, word) in zip(ids, words))
    encode = per_call(multinomial_hash, words, mults)
    decode = per_call((id, counts) -> Int(first(multinomial_unhash(id, counts))), ids, mults)
    # Time the complete public round trip, including equality of all sites.
    roundtrip = per_call(words, mults; check_all=true) do word, counts
        multinomial_unhash(multinomial_hash(word, counts), counts) == word
    end
    println(join(mults, "/"), " hash ", encode, " unhash ", decode,
            " verified round trip ", roundtrip)
end

function bench_fcc(volume, algorithm)
    parent = ParentLattice([0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0])
    sites = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
    concentration = Concentration([1//2, 1//2])
    cells = VolumeRange(volume:volume)
    run_case() = enumerate_structures(parent, sites; supercells=cells,
        concentration, algorithm, skip_resource_check=true)
    expected = length(run_case())
    times = Float64[]
    for _ in 1:5
        start = time_ns()
        result = run_case()
        elapsed = time_ns() - start
        @assert length(result) == expected
        push!(times, elapsed / 1e6)
    end
    println("FCC ", volume, " ", algorithm, " ", expected, " structures ",
            round(sort!(times)[3], digits=1), " ms")
end

println("Julia ", VERSION, " on ", Sys.CPU_NAME, ", threads = ", Threads.nthreads())
println(pathof(Enumlib))
println("Public API, median of 9 batches of 4096 shuffled colorings")
for mults in ([8, 8], [15, 17], [4, 4, 4], [6, 6, 6], [4, 20], [10, 10])
    bench_codec(mults)
end
println("FCC 1:1, median of 5 runs, resource check skipped")
bench_fcc(14, :multinomial)
bench_fcc(16, :multinomial)
bench_fcc(16, :auto)
