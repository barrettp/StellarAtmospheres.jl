# Performance

The figures here are from an Apple silicon machine with 36 GB of memory and Julia 1.13.5 with one Julia thread, with
`Constants(:tlusty)` and `Tlusty208()`. There is no benchmark suite yet, so they are not checked as the code changes.

## A whole chain

LTE, then non-LTE continuum, then lines, for hydrogen, helium, carbon, magnesium and silicon at 20000 K:

| | time | peak memory |
| :--- | ---: | ---: |
| TLUSTY 208, three runs | 160 s | not measured |
| this package, one call of `converge` | 637 s | 1.3 GiB |

Both take 19, 23 and 30 iterations.

## One iteration

The carbon model at 20000 K, with 13908 frequencies, 173 levels and 70 depths, after compilation. The process takes
0.8 GiB at most.

| stage | time | allocations | allocated |
| :--- | ---: | ---: | ---: |
| radiative rates (`irradiate`) | 1.5 s | 9000 | 0.09 GiB |
| linearized equations (`linearize`) | 3.4 s | 26 000 | 0.20 GiB |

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

The package's own loops run on one thread, although the depths and the frequencies are largely independent.
