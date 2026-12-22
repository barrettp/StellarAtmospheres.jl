# Performance

The figures here are from an Apple silicon machine with 10 performance and 4 efficiency cores and 36 GB of memory, and
Julia 1.13.5, with `Constants(:tlusty)` and `Tlusty208()`. There is no benchmark suite yet, so they are not checked as
the code changes.

## A whole chain

LTE, then non-LTE continuum, then lines, for hydrogen, helium, carbon, magnesium and silicon at 20000 K:

| | time | peak memory |
| :--- | ---: | ---: |
| TLUSTY 208, three runs | 160 s | not measured |
| this package, one call of `converge`, one thread | 637 s | 1.3 GiB |
| the same with 14 threads | 116 s | 1.5 GiB |

Both take 19, 23 and 30 iterations.

## A full B star

The B star of the TLUSTY distribution, 1127 levels, 123396 frequencies and 50 depths, 24 iterations:

| | time | peak memory |
| :--- | ---: | ---: |
| TLUSTY 208 | 75 min | 0.6 GiB |
| this package, 8 threads | 29 min | 8.4 GiB |

The line profiles are 3.1 GiB of the memory.

## One iteration

The carbon model at 20000 K, with 13908 frequencies, 173 levels and 70 depths, after compilation. The process takes
less than 1 GiB.

| threads | radiative rates (`irradiate`) | linearized equations (`linearize`) |
| ---: | ---: | ---: |
| 1 | 1.5 s | 3.6 s |
| 4 | 0.41 s | 1.2 s |
| 8 | 0.22 s | 0.63 s |
| 14 | 0.16 s | 0.54 s |

With one thread, they make 9000 and 26 000 allocations, of 0.09 and 0.20 GiB. Each loop that is shared among threads
adds a few, to 9400 and 39 000 allocations with 14 threads.

## Threads

Start Julia with more than one thread to use them, for example `julia -t auto`. Shared among them are

- over the depths, the opacities and their derivatives, the radiative rates, and the sums of the linearized equations
  and of the rate equations;
- over the frequencies, the solution of the transfer equation and the derivatives of the source function.

The results are the same, bit for bit, with any number of threads: each task has work arrays of its own, and each sum
is filled by one task in the order of the frequencies. BLAS is held to one thread while the tasks run, so that the two
do not compete for the processors.

## Keeping allocations down

- Small arrays of fixed size, those of the angle points and the depth columns of the transfer equation, are static
  arrays ([StaticArrays.jl](https://github.com/JuliaArrays/StaticArrays.jl)), so that solving the equation at one
  frequency allocates nothing. The solver is compiled once for each number of angle points and depths, which takes a
  fraction of a second.
- The derivatives of the opacities with respect to the level populations are held for 256 frequencies at a time, and
  only those of the linearized frequencies are kept.
- What depends on the depth alone is computed once for all frequencies.
- A function that would choose among types at run time passes the choice on to another function, in which the types are
  known.

To see where allocations happen, use `Profile.Allocs`:

```julia
using Profile
Profile.Allocs.@profile sample_rate = 0.01 linearize(Feautrier(), spec, atoms, abund, model, freq)
results = Profile.Allocs.fetch()
```

## Not done

The line profiles, the populations and the solution of the block tridiagonal system are computed by one thread. The
profiles, 0.08 s of each iteration, are the largest of these.
