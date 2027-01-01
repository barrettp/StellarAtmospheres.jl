using StellarAtmospheres
using StellarAtmospheres: Records, tokenize, format, scan
using Test
using PhysicalConstants
using ForwardDiff

const REF = joinpath(@__DIR__, "reference")

const DEFAULT_BEHAVIOUR = behaviour()

delete!(ENV, "TLUSTY")      # the default folder of the data files: the tests give theirs themselves

@info "running the tests" threads = Threads.nthreads()     # shows in the log how CI ran them

# the reference results come from TLUSTY, which has its own values of the physical constants and some slips of its own
constants!(Constants(:tlusty))
behaviour!(Tlusty208())

@testset "Constants" begin
    K, T = Constants(), Constants(:tlusty)
    @test constants() == T && K != T
    @test constants(() -> constants(), K) == K && constants() == T      # a scoped change is undone
    @test_throws ErrorException constants(() -> error("fails"), K)
    @test constants() == T
    @test Constants(K; PLANCK = 1.0).PLANCK == 1.0 && Constants(K; PLANCK = 1.0).BOLTZMANN == K.BOLTZMANN
    for f in fieldnames(Constants)       # the Fortran values are rounded: they agree with CODATA to 5e-4
        # except TLUSTY's gravitational constant, 6.668e-8, and solar mean density, 5.9, which are 0.1% off
        rtol = startswith(string(f), r"GRAVITATION|SOLAR_DENSITY") ? 1e-3 : 5e-4
        @test getfield(T, f) ≈ getfield(K, f) rtol = rtol
    end
    # relations between the fields that hold for CODATA
    @test K.HK ≈ K.PLANCK / K.BOLTZMANN rtol = 1e-14
    @test K.THETA ≈ K.EV / (K.BOLTZMANN * log(10)) rtol = 1e-14
    @test K.SIG4P ≈ K.SIGMA_SB / 4π rtol = 1e-14
    @test K.SAHA ≈ 2.0707e-16 rtol = 1e-4
    @test K.SIH0 ≈ 2.8154e29 rtol = 1e-4
    @test K.FF0 ≈ 3.6923e8 rtol = 1e-4
    @test Constants(PhysicalConstants.CODATA2018).PLANCK == K.PLANCK                 # the exact SI value since 2019
    @test constants!(T) == T
    @test sprint(show, K) == "Constants(CODATA 2022)" && sprint(show, T) == "Constants(tlusty)"
end

@testset "Threads" begin
    S = StellarAtmospheres
    BLAS = S.BLAS
    # every item is taken once, by one of the tasks
    taken, by = zeros(Int, 100), zeros(Int, 100)
    S.spread((i, worker) -> (taken[i] += 1; by[i] = worker), 100, 4)
    @test all(==(1), taken)
    @test all(in(1:4), by)
    # an exception of a task reaches the caller as it is, and leaves BLAS as it was
    n = BLAS.get_num_threads()
    @test_throws ArgumentError S.spread((i, _) -> i == 7 && throw(ArgumentError("seven")), 10, 4)
    @test BLAS.get_num_threads() == n
    @test S.share(70, 1) == [1:70]
    @test reduce(vcat, S.share(70, 4)) == 1:70
    @test reduce(vcat, S.share(3, 4)) == 1:3
end

@testset "StellarAtmospheres.jl" begin

    @testset "list-directed values" begin
        @test tokenize("  35000. 4.0        ! TEFF, GRAV") == ["35000.", "4.0"]
        @test tokenize("   1     0     9      0    100      0    ' H 1' './data/h1.dat'") ==
              ["1", "0", "9", "0", "100", "0", " H 1", "./data/h1.dat"]
        @test tokenize("''") == [""]
        @test tokenize("'  ' x, y") == ["  ", "x", "y"]
        d = Records(IOBuffer("* comment\n! another\n1 2\n\n3\n4 5 6\n"))
        @test take!(d, 3) == ["1", "2", "3"]          # skips the blank record, spans two records
        @test take!(d, 2) == ["4", "5"]               # the rest of the record is discarded
        @test_throws EOFError take!(d, 1)
    end

    @testset "Keywords" begin
        @test length(KEYWORDS) == 237 && length(unique(k[2] for k in KEYWORDS)) == 237
        @test all(k -> k[4] isa k[3] && Base.isidentifier(string(k[2])), KEYWORDS)
        kw = parse(Keywords, "IFRYB=1,IFMOL=1,IHYDPR=2\nIPRINT=3, ITEK=40 IACC=40\nTAUDIV=1.e-2 CHMAX=1.D-5")
        @test kw == (rybicki = :simple, molecules = true, hydrogenprofile = :tremblay, kantorovich = 40, ngstart = 40, τdiv = 1e-2, Δmax = 1e-5)
        @test parse(Keywords, "") == (;) && parse(Keywords, "IPRINT=3") == (;)         # IPRINT is not a keyword; it is skipped with its value
        @test parse(Keywords, "ND=50 ND=60") == (nd = 60,)                      # the last value counts
        @test parse(Keywords, "TAUF=1e-9 ND") == (τ₁ = 1e-9,)                    # a word matches the leading characters of a keyword
        @test parse(Keywords, "TAUFIRST=1e-9") == (;)                           # but not more than six characters
        @test_throws ArgumentError parse(Keywords, "IFRYB=1.5")
        @test_throws ArgumentError parse(Keywords, "TAUFIR=abc")
        @test parse(Keywords, "ITLUCY=2, IACLT=8, IACLDT=3") == (nlucy = 2, ngtemp = 8, ngtempstep = 3)
        @test StellarAtmospheres.resolve((nd = 5,), :nd) == 5 && StellarAtmospheres.resolve((;), :nd) == 70
        @test StellarAtmospheres.resolve((;), :τ₁) == 1e-7 && StellarAtmospheres.KEYWORD_DEFAULTS[:hmix] == -1.0
        @test StellarAtmospheres.KEYWORD_INDEX[:ifryb] == StellarAtmospheres.KEYWORD_INDEX[:rybicki]
    end

    @testset "Names for the numbers of a keyword file" begin
        S = StellarAtmospheres
        kw = parse(Keywords, "IOPTAB=-2, MLTYPE=2, ISPLIN=5, IOPHMI=0, IOPCH=2, ISPODF=3, IH2P=-1, IFRAYL=-1, IWINBL=2, ICHANG=-1")
        @test kw == (table = :tabulated, mltype = :ml2, scheme = :dfe, hminus = false, ch = true, sampling = :dense,
                     h2pluscons = false, rayleigh = :table, windblanketing = :irradiation, change = :detailed)
        @test_throws ArgumentError parse(Keywords, "ISPLIN=4")
        @test_throws ArgumentError parse(Keywords, "MODREF=-1")
        @test_throws "rayleigh = :analytical is none of" S.admit(:rayleigh, :analytical)     # not taken for another name
        @test_throws TypeError S.partition(1, 1, 12000.0, 1e14, 50.0; irwin = 1)           # nor a number for a switch
        for name in (keys(S.KEYWORD_NAMES)..., keys(S.KEYWORD_NUMBERS)...)                  # each default is a name
            @test S.KEYWORD_DEFAULTS[name] in S.choices(name)
        end
        for name in (S.KEYWORD_POSITIVE..., S.KEYWORD_NONZERO..., S.KEYWORD_UNSIGNED...)    # and each switch a Bool
            @test S.KEYWORD_DEFAULTS[name] isa Bool
        end
    end

    @testset "Rules of NSTPAR" begin
        scale = StellarAtmospheres.scale
        @test scale(2.0, 1e15) == 2e15 && scale(3.0e15, 1e15) == 3e15 && scale(0.0, 1e15) == 0.0
        @test StellarAtmospheres.mix(:ml2) == (1.0, 2.0, 16.0) && StellarAtmospheres.mix(:ml1) == (1 / 8, 1 / 2, 16.0)
    end

    @testset "Spec: hhe35 (H-He O star)" begin
        for name in ("hhe35lt", "hhe35nc", "hhe35nl")
            s, kw = read(joinpath(REF, "hhe", name * ".5"), Spec)
            @test s.object == Star(35000.0, 4.0)
            @test s.nfread == 50
            @test s.keywordfile == "" && kw == (;)
            @test [a.mode for a in s.abundances] == [2, 2, 0, 0, 0, 1, 1, 1]
            @test length(s.ions) == 6 - 1 && count(i -> i.ilast == 0, s.ions) == 3
            @test weigh(s.object) ≈ 1.0e4 rtol = 1e-6
        end
        lt, nc, nl = (read(joinpath(REF, "hhe", n * ".5"), Spec).spec for n in ("hhe35lt", "hhe35nc", "hhe35nl"))
        @test (lt.lte, lt.ltgrey) == (true, true)
        @test (nc.lte, nc.ltgrey) == (false, false)
        # the lines step differs from the continuum step only in ILVLIN
        @test [i.ilvlin for i in nc.ions if i.ilast == 0] == [100, 100, 100]
        @test [i.ilvlin for i in nl.ions if i.ilast == 0] == [0, 0, 0]
        # level numbering and ion parameters, as printed by TLUSTY (.6 file, "EXPLICIT IONS INCLUDED")
        @test [(l.label, l.nfirst, l.nlast, l.nnext, l.iz, l.iupsum, l.icup) for l in tabulate(nl)] ==
              [(" H 1", 1, 9, 10, 1, -100, 16), ("He 1", 11, 24, 25, 1, 0, 16), ("He 2", 25, 38, 39, 2, 0, 32)]
    end

    @testset "Spec: white dwarf with keyword file" begin
        s, kw = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
        @test s.object == Star(10000.0, 8.0) && s.nfread == 200
        @test s.keywordfile == "cwd.flag"
        @test (kw.rybicki, kw.molecules, kw.hydrogenprofile, kw.kantorovich, kw.ngstart) == (:simple, true, :tremblay, 40, 40)
        @test kw.hmix == 0.6 && kw.mltype === :ml2 && kw.τdiv == 1e-2
        @test [(l.nfirst, l.nlast, l.nnext) for l in tabulate(s)] == [(1, 16, 17)]
        @test_throws ArgumentError read(joinpath(REF, "cwd", "t100g80l.5"), Spec; dir = REF)  # keyword file not found
    end

    @testset "Spec: accretion disk" begin
        s, kw = read(joinpath(REF, "disk", "d1lt.5"), Spec)
        @test s.object == Disk(0.8, 1e-9, 0.01, 2.0)
        @test kw.αvisc == 0.3 && kw.dm1 == 3e-4
    end

    @testset "Spec: B star with ODF iron data" begin
        s, kw = read(joinpath(REF, "bstar", "BGA20000g400v2a.5"), Spec)
        @test s.object == Star(20000.0, 4.0) && s.nfread == 2000
        @test length(s.abundances) == 30
        @test count(i -> i.ilast == 0, s.ions) == 35
        odf = [i for i in s.ions if i.extra isa ODFSpec]
        @test [i.label for i in odf] == ["Fe 2", "Fe 3", "Fe 4", "Fe 5"]
        @test odf[1].extra == ODFSpec(0, 0, "data/gf2601.gam", "data/gf2601.lin", "data/fe2p_14+11lev.rap")
        @test (kw.nd, kw.sampling, kw.niter, kw.nλ) == (50, :opacity, 0, 3)
    end

    @testset "Spec built in code" begin
        # everything that a specification says, with the paths without "./" and ILVLIN above the levels, however far,
        # for all the lines in detailed balance
        ions(s) = [(i.atom, i.charge, i.nlevels, i.ilast, min(i.ilvlin, i.nlevels + 1), i.nonstd, i.label,
                    replace(strip(i.file), r"^\./" => ""), i.extra, i.lte) for i in s.ions]
        elements(s) = [(a.mode, a.abundance, a.modpf, a.profile) for a in s.abundances]
        flags(s) = (s.object, s.lte, s.ltgrey, s.nfread, s.iabset, s.pfmode, s.changes, s.blanketing, s.grid)
        same(a, b) = flags(a) == flags(b) && ions(a) == ions(b) && elements(a) == elements(b)
        deck(path...) = read(joinpath(REF, path...), Spec).spec

        hhe = (HI, Ion(HeI; levels = 14), HeII)                     # He II takes 14 levels by default
        balanced = [Ion(i; balanced = :all) for i in hhe]
        light = (:C, :N, :O)
        built = Spec(Star(35000, 4), hhe; background = light)
        @test same(built, deck("hhe", "hhe35nl.5"))
        @test same(Spec(Star(35000, 4), balanced; background = light), deck("hhe", "hhe35nc.5"))
        @test same(Spec(Star(35000, 4), balanced; background = light, lte = true), deck("hhe", "hhe35lt.5"))

        # the B star, with 46 records of the ion table and the iron files
        all_levels = [HI, HeI, Ion(HeII; levels = 20), CI, CII, CIII, CIV, NI, NII, NIII, NIV, NV, OI, OII, OIII, OIV, OV,
                      NeI, NeII, NeIII, NeIV, MgII, AlII, AlIII, SiII, SiIII, SiIV, SII, SIII, SIV, SV, FeII, FeIII,
                      FeIV, FeV]
        others = (:F, :Na, :P, :Cl, :Ar, :K, :Ca, :Sc, :Ti, :V, :Cr, :Mn, :Co, :Ni, :Cu, :Zn)
        @test same(Spec(Star(20000, 4), reverse(all_levels); background = others, frequencies = 2000),
                   deck("bstar", "BGA20000g400v2a.5"))

        # the atoms and abundances that they make
        spec = deck("hhe", "hhe35nl.5")
        a, b = assemble(built; dir = REF), assemble(spec; dir = REF)
        level(l) = (l.label, l.E, l.g, l.n, l.lte)
        @test level.(a.levels) == level.(b.levels)
        @test [(t.lower, t.upper, t.mode) for t in a.transitions] == [(t.lower, t.upper, t.mode) for t in b.transitions]
        @test compose(built; dir = REF).abundance == compose(spec; dir = REF).abundance

        # the abundances, the elements without explicit levels and the solar sets
        s = Spec(Star(35000, 4), (HI,); abundance = (He = 0.15, C = Solar(2)), background = [:N], solar = :grevesse1998)
        @test [(e.mode, e.abundance) for e in s.abundances] ==
              [(2, 0.0), (1, 0.15), (0, 0.0), (0, 0.0), (0, 0.0), (1, -2.0), (1, 0.0)]
        @test s.iabset == 2 && compose(s; dir = REF).abundance[2, 1] ≈ 0.15
        @test compose(s; dir = REF).abundance[6, 1] ≈ 2 * StellarAtmospheres.ELEMENTS[6].grevesse1998
        @test Spec(Star(35000, 4), (HI,); solar = :asplund2009).iabset == 1
        all_elements = Spec(Star(35000, 4), (HeI,); background = :all)
        @test [e.mode for e in all_elements.abundances] == [1; 2; fill(1, 28)]
        profile = fill(0.1, 70)
        s = Spec(Star(35000, 4), (HI,); abundance = Dict(:He => profile))
        @test compose(s; dir = REF).abundance[2, :] == profile

        # the settings of an ion
        @test [(i.atom, i.charge) for i in Spec(Star(35000, 4), (HI, H⁻)).ions] == [(1, -1), (1, 0), (1, 1)]
        @test Spec(Star(35000, 4), (Hm, HI)).ions[1].label == " H- "
        @test Ion(HeI; levels = 14) == Ion(:He, 0; levels = 14) && HeII == Ion(:He, 1)
        @test sprint(show, FeII) == "Ion(:Fe, 1)"
        record(ion) = IonSpec(ion, REF)
        @test record(Ion(HI; balanced = 1)).ilvlin == 2 && record(Ion(HI; lte = true)).lte
        @test record(Ion(HeI; file = "data/he1.dat")).nlevels == 24          # all the levels of a file
        @test record(Ion(:Ar, 0; file = "data/h1.dat", levels = 3)).nlevels == 3
        @test record(FeII).extra == ODFSpec(0, 0, "data/gf2601.gam", "data/gf2601.lin", "data/fe2p_14+11lev.rap")
        @test record(Ion(FeII; file = "data/h1.dat", levels = 9)).extra === nothing
        @test record(Ion(HI; upper = UpperSum(1, 0, 0, 0))).extra == UpperSum(1, 0, 0, 0)

        # the folder of the data files is that of the environment variable TLUSTY
        @test StellarAtmospheres.root() == pwd()
        withenv("TLUSTY" => REF) do
            @test StellarAtmospheres.root() == REF
            @test length(assemble(built).levels) == length(a.levels)
        end

        @test Star(35000, 4) == Star(35000.0, 4) == Star(35000.0, 4.0)
        @test Disk(1, 1e-9, 1, 2) == Disk(1.0, 1e-9, 1.0, 2.0)

        for wrong in (() -> Ion(:Xx, 0), () -> Ion(:He, 2), () -> Ion(:He, -1), () -> Ion(HI; balanced = :none),
                      () -> Ion(HI; balanced = -1), () -> Ion(HI; levels = 0), () -> record(Ion(:Ar, 0)),
                      () -> record(Ion(HI; iron = ("a", "b"))), () -> record(Ion(FeII; upper = UpperSum(1, 0, 0, 0))),
                      () -> Spec(Star(35000, 4), (CI, CIII)), () -> Spec(Star(35000, 4), (HI, HI)),
                      () -> Spec(Star(35000, 4), (HI,); solar = :sun), () -> Spec(Star(35000, 4), (HI,); background = :C),
                      () -> Spec(Star(35000, 4), (HI,); abundance = (He = 0,)), () -> Solar(0),
                      () -> Spec(Star(35000, 4), (HI,); abundance = (Ga = Solar(1),)))
            @test_throws ArgumentError wrong()
        end
    end

    @testset "Model files" begin
        @test format(1.0, 15, 6) == "   1.000000E+00"
        @test format(-2.5e-7, 13, 6) == "-2.500000E-07"
        @test format(0.0, 13, 6) == " 0.000000E+00"
        @test format(1.5e100, 15, 6) == "   1.500000+100"
        @test scan(Float64, "1.500000+100") == 1.5e100 && scan(Float64, "2.0E-03") == 2e-3
        @test scan(Float64, "-1") == -1 && scan(Float64, "+20") == 20 && scan(Float64, "-3.5-10") == -3.5e-10
        for (file, disk) in (("hhe35nl.7", false), ("d1nl.7", true), ("t100g80l.7", false))
            path = joinpath(REF, "models", file)
            m = read(path, Model; disk)
            @test write(IOBuffer(), m) == filesize(path)
            io = IOBuffer(); write(io, m)
            @test String(take!(io)) == read(path, String)           # byte-identical round trip
        end
        h = read(joinpath(REF, "models", "hhe35nl.7"), Model)
        @test (count(h), count(h, Levels())) == (70, 39) && !hasmolecules(h) && !isdisk(h)
        d = read(joinpath(REF, "models", "d1nl.7"), Model; disk = true)
        @test (count(d), count(d, Levels())) == (70, 39) && isdisk(d)
        w = read(joinpath(REF, "models", "t100g80l.7"), Model)
        @test (count(w), count(w, Levels())) == (70, 17) && hasmolecules(w)
        @test_throws DimensionMismatch Model([1.0, 2.0], [1.0], [1.0, 2.0], [1.0, 2.0])
        lte = Model(h.dm, h.temp, h.elec, h.dens)
        @test count(lte, Levels()) == 0 && startswith(let io = IOBuffer(); write(io, lte); String(take!(io)); end, "   70    3\n")
        mktempdir() do dir
            write(joinpath(dir, "x.7"), h)
            @test read(joinpath(dir, "x.7"), Model) == h
        end
    end
end

@testset "Atomic data" begin
    # A small synthetic ion file that exercises every kind of record.
    synthetic = """
    ****** Levels
     0.   0.  0 ' lev1 ' 0 0. 0
     1.5  3.  2 ' lev2 ' 0 0. 0
     9.9  2.  -3 ' lev3 ' 0 0. 0
     9.9  2.  3 ' unused ' 0 0. 0
    ****** Continuum transitions
      1 4  5  2  0  1  3  0. 0.
      2.6D15
      1.0 2.0 3.0 4.0
      2 4  1  103  0  0  0  0. 0.  1
      0.1 0.2 0.3
      1. 2. 3.
      1 2
       1000. 2000.
       1.D-9 2.D-9
      3 4  1  1  0  0  0  9.825-20 0.
      4 4  1  1  0  0  0  0. 0.
    ****** Line transitions
     1 2 -1 1 0 0 0 0.5 0.
      T 1 3 4.55 0.
      -9. -1.5 0.3 0. 1.
     1 3 1 2 0 0 0 0.1 0.
      T 4 2 -3. 0.
      0. 3. 1. 1.
     2 3 -2 0 0 0 0 0. 0.
      3 3 5 1.5 15. 15. 3
     1 5 1 2 0 0 0 0. 0.
      T 3 5 2. 0.
     1 6 -2 0 0 0 0 0. 0.
      3 3 5 1.5 15. 15. 3
     2 3 103 2 0 0 0 0. 0.
      1215.67
     1 2 3 0 0 0 0 0. 0.
     1 2 3 0 0 0 0 0. 0.
     1 3 0 0 0 0 0 0. 0. 1 ! a line with one collision table
      1 2
      100. 200.
      1.D-5 2.D-5
    ****** Energy bands
    2
     1000.
     2000.
    1
     500.
    """
    synthetic = join(strip.(split(synthetic, '\n')), '\n')
    a = read(IOBuffer(synthetic), AtomicData; nlevels = 3)
    @test length(a.levels) == 3 && a.levels[2] == LevelData(1.5, 3.0, 2, " lev2 ", nothing, 0)
    @test length(a.continuum) == 3
    c1, c2, c3 = a.continuum
    @test (c1.lower, c1.upper, c1.mode, c1.linear) == (1, 4, 5, 1:3)
    @test c1.νcut == 2.6e15 && c1.xsection == Peach(1.0, 2.0, 3.0, 4.0)
    @test c2.xsection == Tabular([0.1, 0.2, 0.3], [1.0, 2.0, 3.0]) && isempty(c2.linear)
    @test c2.tables == [TabularCollision(Electron(), [1000.0, 2000.0], [1e-9, 2e-9])]
    @test c3.σ₀ == 9.825e-20 && c3.xsection == Hydrogenic(true)         # an exponent without letter, as Fortran accepts
    @test length(a.lines) == 7
    l1, l2, l3, l4, l5, l6, l7 = a.lines
    @test l1.profile == Voigt(Damping(-9.0, -1.5, 0.3, 0.0, 1.0)) && !l1.exact
    @test l1.sampling == Sampling(true, 1, 3, 4.55, 0.0, nothing)
    @test l2.profile == Stark() && l2.sampling.grid == ([0.0, 3.0], [1.0, 1.0])
    @test l3.superline == Superline((3, 3, 5), (1.5, 15.0, 15.0), 3) && l3.sampling === nothing
    @test (l4.mode, l4.ν) == (3, 2.997925e18 / 1215.67)
    @test l5.sampling === nothing && l5.superline === nothing
    @test l7.mode == 0 && length(l7.tables) == 1 && l7.tables[1].Ω == [1e-5, 2e-5]
    @test a.bands == ([1000.0, 2000.0], [500.0]) && isempty(a.trailer)
    # without a limit on the levels nothing is skipped
    all_ = read(IOBuffer(synthetic), AtomicData)
    @test (length(all_.levels), length(all_.continuum), length(all_.lines)) == (4, 4, 9)
    # repeated ODF line records are dropped when ODFs are used
    @test length(read(IOBuffer(synthetic), AtomicData; nlevels = 3, ispodf = :opacity).lines) == 6

    # level conventions
    @test measure(LevelData(0.0, 0.0, 0, "", nothing, 0), 2, 1) ≈ constants().EH / 4
    @test measure(LevelData(0.0, 0.0, 0, "", nothing, 0), 1, 2) ≈ 4constants().EH
    @test measure(LevelData(13.6, 2.0, 1, "", nothing, 0), 1, 1) ≈ 13.6 * 1.6018e-12
    @test measure(LevelData(109737.0, 2.0, 1, "", nothing, 0), 1, 1) ≈ 109737.0 * 1.9857e-16
    @test measure(LevelData(3.288e15, 2.0, 1, "", nothing, 0), 1, 1) ≈ constants().PLANCK * 3.288e15
    @test measure(LevelData(-3.288e15, 2.0, 1, "", nothing, 0), 1, 1) < 0
    @test measure(LevelData(3.288e15, 2.0, 9, "", MergedLevel(), 0), 9, 1) == 0
    @test weigh(LevelData(0.0, 0.0, 0, "", nothing, 0), 3) == 18.0
    @test quantize(LevelData(0.0, 2.0, 0, "", nothing, 0), 3) == (3, false)
    @test quantize(LevelData(0.0, 2.0, -2, "", nothing, 0), 3) == (2, true)

    # the hydrogen and helium files, against the level table that TLUSTY prints (hhe35nl.6)
    table = Dict{Int,NamedTuple}()
    for line in eachline(joinpath(REF, "hhe", "levels.txt"))
        t = split(line)
        table[parse(Int, t[1])] = (label = join(t[2:end-12], ' '), freq = scan(Float64, t[end-9]), g = scan(Float64, t[end-8]),
                                   nq = parse(Int, t[end-7]), imodl = parse(Int, t[end-3]))
    end
    spec = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec).spec
    ions = [i for i in spec.ions if i.ilast == 0]
    @test length(table) == 39
    for (ion, lv) in zip(ions, tabulate(spec))
        data = read(joinpath(REF, "data", basename(ion.file)), AtomicData; nlevels = ion.nlevels)
        @test length(data.levels) == ion.nlevels
        for (j, level) in enumerate(data.levels)
            row = table[lv.nfirst+j-1]
            @test measure(level, j, lv.iz) / constants().PLANCK ≈ row.freq rtol = 1e-7
            @test weigh(level, j) == row.g
            @test quantize(level, j)[1] == row.nq
            @test join(split(level.label), ' ') == row.label
        end
    end
    h = read(joinpath(REF, "data", "h1.dat"), AtomicData; nlevels = 9)
    @test (length(h.continuum), length(h.lines)) == (9, 36)
    @test h.continuum[1].νcut == 2.6e15 && h.continuum[1].upper == 10
    @test h.lines[1].sampling == Sampling(true, 3, 27, 1022.0, 0.0, nothing)
    @test h.lines[end].mode == 0 && h.lines[end].lower == 8
    he1 = read(joinpath(REF, "data", "he1.dat"), AtomicData)
    @test length(he1.levels) >= 14
    @test length(read(joinpath(REF, "data", "he1.dat"), AtomicData; nlevels = 14).levels) == 14
    # records compare by value, and equal records have the same hash (their arrays are compared and hashed by value too)
    again = read(joinpath(REF, "data", "he1.dat"), AtomicData)
    @test again == he1 && isequal(again, he1) && hash(again) == hash(he1) && length(unique([he1, again])) == 1
    tab() = Tabular([0.0, 1.0], [0.5, 0.2])
    @test hash(tab()) == hash(tab()) && haskey(Dict(tab() => 1), tab())
    @test Peach(1.0, 2.0, 3.0, 0.0) != Henry(1.0, 2.0, 3.0, 0.0) && hash(Peach(1.0, 2.0, 3.0, 0.0)) != hash(Henry(1.0, 2.0, 3.0, 0.0))
    m() = StellarAtmospheres.DepthGrid(:limits, [1.0, 2.0])
    @test hash(m()) == hash(m()) && length(Set([m(), m()])) == 1
end

# The B star of the TLUSTY distribution (1127 levels, 123396 frequencies), against the model that it ships. It needs the
# distribution around the data directory and some 7 GiB of memory:
#   TLUSTY_DATA=~/Development/tlusty208/data TLUSTY_FULL=1 julia --project=. -e 'using Pkg; Pkg.test()'
if haskey(ENV, "TLUSTY_FULL") && haskey(ENV, "TLUSTY_DATA")
    @testset "B star of the TLUSTY distribution (TLUSTY_FULL)" begin
        root = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
        case = joinpath(root, "tests", "tlusty", "bstar")
        spec, kw = read(joinpath(case, "BGA20000g400v2a.5"), Spec)
        a = assemble(spec; dir = root, kw...)
        abund = compose(spec; dir = root, kw...)
        freq = sample(spec, a; kw...)
        @test length(freq.ν) == 123396
        start = read(joinpath(case, "BGA20000g400v2.7"), Model)
        c = converge(Feautrier(), spec, a, abund, start, freq; kw..., dir = root)     # niter = 0 in its keyword file
        theirs = read(joinpath(case, "results", "BGA20000g400v2a.7"), Model)
        @test all(all(isapprox.(getfield(c.model, f), getfield(theirs, f); rtol = 1e-6)) for f in (:temp, :elec, :dens))
        # the populations of the levels that hold more than a hundredth of their element; builds of TLUSTY differ by 5e-3
        for z in unique(ion.atom for ion in a.ions), id in axes(theirs.popul, 2)
            levels = [n for ion in a.ions if ion.atom == z for n in ion.nfirst:ion.nlast]
            total = sum(n -> theirs.popul[n, id], levels)
            @test all(n -> theirs.popul[n, id] <= total / 100 || isapprox(c.model.popul[n, id], theirs.popul[n, id]; rtol = 1e-2),
                      levels)
        end
    end
end

# Every ion data file of the TLUSTY distribution parses, if the data directory is available:
#   TLUSTY_DATA=~/Development/tlusty208/data julia --project=. -e 'using Pkg; Pkg.test()'
if haskey(ENV, "TLUSTY_DATA") && isdir(expanduser(ENV["TLUSTY_DATA"]))
    @testset "All ion data files in TLUSTY_DATA" begin
        dir = expanduser(ENV["TLUSTY_DATA"])
        files = [f for f in sort(readdir(dir; join = true)) if isfile(f) && !islink(f) && occursin("Levels", open(readline, f))]
        @test length(files) > 50
        for f in files
            a = read(f, AtomicData)
            @test !isempty(a.levels) && !isempty(a.continuum)
        end
    end
end

@testset "Optional records of the input file" begin
    star = read(joinpath(REF, "hhe", "hhe35nl.5"), String)
    disk = read(joinpath(REF, "disk", "d1lt.5"), String)
    mktempdir() do tmp
        # an input file with a keyword file `k` and `extra` appended after the ion table
        function input(base, keywords, extra; ltgrey = nothing)
            write(joinpath(tmp, "k"), keywords)
            t = replace(base, r"''|'param'" => "'k'")
            ltgrey === nothing || (t = replace(t, r"^ *[TF] +[TF]"m => ltgrey))
            read(IOBuffer(t * extra), Spec; dir = tmp).spec
        end

        # nothing optional: no records are consumed, and trailing text after the ion table is ignored
        s = input(star, "", "garbage that is not read\n")
        @test isempty(s.changes) && s.blanketing === nothing && s.grid === nothing

        # ICHANG < 0: one record for each of the 39 levels
        records = join(("$i 0 0 0 0 0 0.\n" for i in 1:39), "")
        s = input(star, "ICHANG=-1", records)
        @test length(s.changes) == 39 && s.changes[5] == LevelChange(5, 0, 0, 0, 0, 0, 0.0)
        @test count(s, Levels()) == 39
        s = input(star, "ICHANG=-1", "0 1 11 0 0 0 2.5\n" * records[1:end-1])    # with a Saha-Boltzmann record first
        @test s.changes[1] == LevelChange(0, 1, 11, 0, 0, 0, 2.5)
        @test_throws EOFError input(star, "ICHANG=-1", "1 0 0 0 0 0 0.\n")       # too few records
        @test isempty(input(star, "ICHANG=1", records).changes)                  # ICHANG > 0 needs no records
        @test isempty(input(star, "ICHANG=-1", ""; ltgrey = " F  T").changes)    # an LTE-grey model starts from scratch

        # wind blanketing
        s = input(star, "IWINBL=3", "0.1 0.2 0.3\n 2\n 1 5 0.9\n 7 8 0.8\n")
        @test s.blanketing == WindBlanketing(:constants, Float64[], (0.1, 0.2, 0.3), [(1, 5, 0.9), (7, 8, 0.8)])
        @test_throws ArgumentError input(star, "IWINBL=1", "0.5 0.5 0.5\n")      # the number of frequencies is needed
        s = read(IOBuffer(replace(star, "''" => "'k'") * "0.5 0.6\n0.7\n"), Spec; dir = (write(joinpath(tmp, "k"), "IWINBL=2"); tmp), nfreq = 3).spec
        @test s.blanketing == WindBlanketing(:irradiation, [0.5, 0.6, 0.7], (0.0, 0.0, 0.0), Tuple{Int,Int,Float64}[])
        @test input(star, "IWINBL=3 TRAD=20000.", "0.1 0.2 0.3\n 0\n").blanketing === nothing   # irradiation turns it off

        # depth grid of the LTE-grey model
        @test input(star, "IDGREY=1", "0.001 1000. 100.\n"; ltgrey = " T  T").grid == DepthGrid(:limits, [0.001, 1000.0, 100.0])
        s = input(star, "ND=4 IDGREY=2", "1e-3 1e-1 1. 10.\n"; ltgrey = " T  T")
        @test s.grid == DepthGrid(:depths, [1e-3, 1e-1, 1.0, 10.0])
        @test input(star, "IDGREY=3", ""; ltgrey = " T  T").grid === nothing
        @test input(star, "IDGREY=1", "0.001 1000. 100.\n").grid === nothing       # only LTGREY reads it
        @test input(disk, "IDGREY=4", "1e-2\n").grid == DepthGrid(:bottom, [1e-2])
        @test input(disk, "IDGREY=6", "1e-3 5.\n").grid == DepthGrid(:range, [1e-3, 5.0])
        @test input(disk, "IDGREY=1", "").grid === nothing
        # records are consumed in the order CHANGE, albedos, grid (the last needs LTGREY, the first does not)
        s = input(disk, "IWINBL=3 IDGREY=2", "0.1 0.2 0.3\n 1\n 1 2 0.5\n 1e-2\n")
        @test s.blanketing.ranges == [(1, 2, 0.5)] && s.grid == DepthGrid(:depths, [1e-2])
    end

    # an explicit H- ion switches off the additional H- opacity
    plain = read(joinpath(REF, "cwd", "t100g80l.5"), Spec).spec
    s = read(joinpath(REF, "optab", "g55nres.5"), Spec).spec
    @test any(i -> i.atom == 1 && i.charge == -1, s.ions)
    @test StellarAtmospheres.hasanion(s) && !StellarAtmospheres.hasanion(plain)
    @test [(l.label, l.nfirst, l.nnext) for l in tabulate(s)][1:3] == [(" H 0", 1, 2), (" H 1", 2, 11), ("Mg 1", 12, 53)]
end

@testset "Atoms: levels and transitions of the explicit ions" begin
    # the table of levels that TLUSTY prints: number, label, ion, ionization frequency, g, n, ion index, ..., LTE flag
    function leveltable(path)
        rows = NamedTuple[]
        for line in eachline(path)
            t = split(line)
            push!(rows, (freq = scan(Float64, t[end-9]), g = scan(Float64, t[end-8]), nq = parse(Int, t[end-7]),
                         iel = parse(Int, t[end-6]), ilt = parse(Int, t[end-2])))
        end
        rows
    end
    function checklevels(a, table)
        @test length(a.levels) == length(table)
        for (l, row) in zip(a.levels, table)
            @test abs(l.E) / constants().PLANCK ≈ row.freq rtol = 1e-7 atol = 1e-3
            @test l.g == row.g && l.n == row.nq && l.ion == row.iel && l.lte == (row.ilt == 1)
        end
    end

    s = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec).spec
    a = assemble(s; dir = REF)
    checklevels(a, leveltable(joinpath(REF, "hhe", "levels.txt")))
    @test a.ions == tabulate(s) && length(a.levels) == count(s, Levels()) == 39

    # all 255 transitions of the model, 174 of them active; the active ones as TLUSTY lists them
    @test length(a.transitions) == 255 && count(t -> t.mode != 0, a.transitions) == 174
    rows = 0
    for line in eachline(joinpath(REF, "hhe", "transitions.txt"))
        f(r) = strip(line[r])           # fixed columns of the Fortran format, after a carriage-control blank
        t = a.transitions[parse(Int, f(2:7))]
        ifr0, ifr1 = parse(Int, f(42:48)), parse(Int, f(49:55))
        @test (t.lower, t.upper, t.mode, t.collision) == (parse(Int, f(8:12)), parse(Int, f(13:17)), parse(Int, f(32:36)), parse(Int, f(37:41)))
        # the oscillator strength of a merged superline is recomputed later (ODFHYS)
        abs(t.mode) == 2 && isline(t) || @test (isline(t) ? t.f : t.σ₀) ≈ scan(Float64, f(56:67)) rtol = 2e-3
        @test iszero(isline(t) ? t.σ₀ : t.f)
        fr0 = scan(Float64, f(68:79))
        @test t.ν ≈ fr0 rtol = 2e-3 atol = 1e-3
        isline(t) && !isempty(t.points) && @test length(t.points) - 1 == ifr1 - ifr0     # number of frequency points of the line
        rows += 1
    end
    @test rows == 174
    @test all(t -> (t.mode != 0) == (t.data isa ContinuumData ? true : t.mode != 0), a.transitions)

    # the data of a few transitions
    lyα = a.transitions[10]
    @test isline(lyα) && (lyα.lower, lyα.upper, lyα.mode, lyα.profile) == (1, 2, -1, Stark())
    @test lyα.sampling == Sampling(true, 3, 53, -1022.0, 0.75 * 35000.0, nothing)   # full profile: 2*27-1 points
    @test a.transitions[1].νcut == 2.6e15 && !isline(a.transitions[1])
    @test a.levels[9].mode isa MergedLevel && a.levels[9].E == 0              # merged level
    @test a.levels[10].g == 1 && a.levels[10].E == 0 && a.levels[10].label == " H 2"

    # the lines are switched off by ILVLIN (the continuum step), the continua stay
    nc = assemble(read(joinpath(REF, "hhe", "hhe35nc.5"), Spec).spec; dir = REF)
    @test count(t -> t.mode != 0, nc.transitions) == 37 && all(t -> !isline(t) || t.mode == 0, nc.transitions)

    # frequency window and cutoffs
    mktempdir() do tmp
        input(kw) = (write(joinpath(tmp, "k"), kw);
                    read(IOBuffer(replace(read(joinpath(REF, "hhe", "hhe35nl.5"), String), "''" => "'k'")), Spec; dir = tmp))
        build(kw) = (r = input(kw); assemble(r.spec; dir = REF, r.keywords...))
        w = build("FRLMAX=1.5e15 FRLMIN=1e14")
        @test all(t -> t.mode == 0 || 1e14 < t.ν < 1.5e15, filter(isline, w.transitions))
        @test count(t -> isline(t) && t.mode != 0, w.transitions) < count(t -> isline(t) && t.mode != 0, a.transitions)
        c = build("CUTLYM=912. CUTBAL=3646.")
        @test c.transitions[1].νcut ≈ 2.997925e18 / 912 && c.transitions[2].νcut ≈ 2.997925e18 / 3646
        @test c.transitions[3].νcut == a.transitions[3].νcut
        # hydrogen line profile modes
        @test build("IHYDPR=1").ihydpr == 21
        @test count(t -> t.profile isa Lemke, build("IHYDPR=1").transitions) > 0
        @test build("IHYDPR=2").ihydpr == 22
        @test parse(Keywords, "IHYDPR=0") == (hydrogenprofile = nothing,)
        @test parse(Keywords, "IHYDPR=1") == (hydrogenprofile = :lemke,)
        @test_throws ArgumentError parse(Keywords, "IHYDPR=3")
        @test_throws "not :voigt" assemble(input("").spec; dir = REF, hydrogenprofile = :voigt)
        @test_throws TypeError assemble(input("").spec; dir = REF, hydrogenprofile = 2)
        # with an opacity table every classical line of the other elements that has no profile type becomes Voigt
        he = build("IOPTAB=1")
        hel = [t for t in he.transitions if isline(t) && t.ion != 1 && abs(t.mode) == 1 && t.mode != 0]
        plain = [t for t in hel if t.data.profile isa Doppler]
        @test !isempty(plain) && all(t -> t.profile isa Voigt && t.profile.damping !== nothing && t.sampling.scheme == 3, plain)
        @test all(t -> typeof(t.profile) == typeof(t.data.profile), [t for t in hel if !(t.data.profile isa Doppler)])
        @test all(t -> t.sampling.nν >= 9 && t.sampling.varying, plain)
    end

    # white dwarf: hydrogen only, with the Lemke profiles
    cwd, kw = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
    w = assemble(cwd; dir = REF, kw...)
    checklevels(w, leveltable(joinpath(REF, "cwd", "levels.txt")))
    @test w.ihydpr == 22

    # an ion with a negative number of levels is kept in LTE
    lte = replace(read(joinpath(REF, "hhe", "hhe35nl.5"), String), "2     0    14      0" => "2     0   -14      0")
    sl = read(IOBuffer(lte), Spec).spec
    @test [i.lte for i in sl.ions if i.ilast == 0] == [false, true, false] && [i.nlevels for i in sl.ions if i.ilast == 0] == [9, 14, 14]
    @test all(l -> l.lte, assemble(sl; dir = REF).levels[11:24])
end

# The same for the opacity-table case, if the full data directory is available
if haskey(ENV, "TLUSTY_DATA") && isdir(expanduser(ENV["TLUSTY_DATA"]))
    @testset "Atoms: all-element model (TLUSTY_DATA)" begin
        dir = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
        s = read(joinpath(REF, "optab", "g55nres.5"), Spec).spec
        a = assemble(s; dir)
        @test length(a.levels) == 112
        for (l, line) in zip(a.levels, eachline(joinpath(REF, "optab", "levels.txt")))
            t = split(line)
            @test abs(l.E) / constants().PLANCK ≈ scan(Float64, t[end-9]) rtol = 1e-7 atol = 1e-3
            @test (l.g, l.n, l.ion, l.lte) == (scan(Float64, t[end-8]), parse(Int, t[end-7]), parse(Int, t[end-6]), t[end-2] == "1")
        end
    end
end

@testset "Equation of state" begin
    S = StellarAtmospheres
    @testset "tables" begin
        # DATA literals without a D exponent are single precision in Fortran
        @test S.ELEMENTS[1].weight == Float64(1.008f0) && S.ELEMENTS[1].weight != 1.008
        @test [S.ELEMENTS[z].symbol for z in (1, 2, 26, 99)] == ["H", "He", "Fe", "Es"] && S.ELEMENTS[26].name == "iron"
        @test length(S.ELEMENTS) == 99 && all(e.Z == z for (z, e) in enumerate(S.ELEMENTS)) && length(S.ELEMENTS[26].χ) == 26
        @test S.ELEMENTS[1].χ[1] ≈ 13.595 rtol = 1e-6
        @test length(S.PARTITIONS) == 30 && all(length(p.stages) == 5 for p in S.PARTITIONS)
        @test sum(length(d.series) for p in S.PARTITIONS for d in p.stages) == 222
        @test sum(length(s.α) for p in S.PARTITIONS for d in p.stages for s in d.series) == 678
    end
    @testset "abundances" begin
        c = compose(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec)
        @test (c.mode, c.stage) == ([2, 2, 0, 0, 0, 1, 1, 1], [2, 3, 0, 0, 0, 5, 5, 5])
        @test c.reference == 1 && count(c) == 70
        @test c.abundance[1, 1] == 1.0
        @test S.ELEMENTS[2].asplund2005 ≈ 10.93 rtol = 1e-6
        @test c.abundance[2, 1] ≈ 10.0^(S.ELEMENTS[2].asplund2005 - 12)
        @test c.ytot[1] ≈ sum(c.abundance[i, 1] for i in 1:8 if c.mode[i] > 0)
        @test c.wmm[1] ≈ c.wmy[1] * constants().HMASS / c.ytot[1]
        @test compose(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec).abundance == c.abundance
    end
    @testset "partition functions" begin
        @test partition(1, 2, 30000.0, 1e14, 100.0) == (1.0, 0.0, 0.0)           # bare proton
        @test partition(1, 3, 30000.0, 1e14, 100.0) == (0.0, 0.0, 0.0)           # no such ion
        @test 1 < partition(2, 1, 20000.0, 1e14, 80.0)[1] < partition(2, 1, 30000.0, 1e14, 80.0)[1]   # He I grows with T
        @test partition(7, 6, 4e4, 1e14, 50.0)[1] == 1.0                         # He-like N VI
        @test partition(8, 8, 4e4, 1e14, 50.0)[1] > partition(8, 8, 4e4, 1e20, 50.0)[1] > 2   # H-like O VIII: pressure ionization with ne
        @test partition(30, 7, 3e4, 1e14, 50.0) == (Float64(S.PARTITIONS[30-7+1].ground), 0.0, 0.0)
        @test partition(6, 8, 3e4, 1e14, 50.0) == (1.0, 0.0, 0.0)                # stage above the atomic number
        @test partition(8, 6, 15000.0, 1e14, 50.0)[1] == 2.0                     # O VI below 18000 K
        @test partition(26, 5, 3e4, 1e14, 50.0)[1] ≈ partition(Iron(), 5, 3e4, 1e14)[1]          # Fe V from the tables of Fischel and Sparks
        @test_throws ArgumentError partition(1, 1, 12000.0, 1e14, 50.0; irwin = true)
        @test_throws ArgumentError partition(40, 1, 3e4, 1e14, 50.0)
    end
    @testset "electron density against TLUSTY" begin
        c = compose(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec)
        rows = [parse.(Float64, split(replace(l, "D" => "e"))) for l in eachline(joinpath(REF, "hhe", "eldens.txt"))]
        @test length(rows) == 158
        # columns: depth, T, N, ne/N guess, ne, ne/N: every call of ELDENS made while building the LTE-grey model
        for r in rows
            res = neutralize(c, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-12
            @test res[2] ≈ r[6] rtol = 1e-12
        end
        @test_throws ArgumentError neutralize(c, 1, 8000.0, 1e15)
        # Fe IV to IX (Fischel and Sparks) and Ni IV to IX (Kurucz levels), against TLUSTY 208
        els = (1e8, 1e13, 1e17)
        feni = [split(l) for l in eachline(joinpath(REF, "data", "pffeni.txt")) if !startswith(l, "#")]
        @test length(feni) == 210
        for f in feni
            ion, k, T = parse(Int, f[2]), parse(Int, f[3]), parse(Float64, f[4])
            ref = parse.(Float64, f[5:7])
            res = f[1] == "F" ? partition(Iron(), ion, T, els[k]) : partition(Nickel(), ion, T)
            @test all(isapprox.(collect(res), ref; rtol = 1e-11, atol = 1e-14 * abs(ref[1])))
            @test partition(f[1] == "F" ? 26 : 28, ion, T, els[max(k, 1)], 5.0)[1] == res[1]
        end
        @test partition(Nickel(), 6, 8000.0) == (6.0, 0.0, 0.0) && partition(Nickel(), 9, 11999.0)[1] == 21.0       # ground-state weights below 12000 K
        @test_throws ArgumentError partition(Iron(), 4, 2500.0, 1e13)
        @test_throws ArgumentError partition(Iron(), 3, 20000.0, 1e13)

        # with Fe and Ni among the elements: the stages IV to IX use the special partition functions
        cf = compose(read(joinpath(REF, "hhe", "hhe35fe.5"), Spec).spec; dir = REF)
        fe = [parse.(Float64, split(l)) for l in eachline(joinpath(REF, "hhe", "eldensfe.txt")) if !startswith(l, "#")]
        @test length(fe) == 158
        for r in fe
            res = neutralize(cf, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-12
            @test res[2] ≈ r[6] rtol = 1e-12
        end

        # below 9000 K: H⁻, H₂ and H₂⁺ take part in the balance of hydrogen
        cc = compose(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec; dir = REF)
        cool = [parse.(Float64, split(l)) for l in eachline(joinpath(REF, "hhe", "eldenscool.txt")) if !startswith(l, "#")]
        @test length(cool) == 142
        for r in cool
            res = neutralize(cc, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-11
            @test res[2] ≈ r[6] rtol = 1e-11
        end
        @test neutralize(cc, 1, 5000.0, 1e15)[2] < 1e-3                   # the starting guess depends on T
        @test neutralize(cc, 1, 3500.0, 1e15)[1] > 0                      # the branch for T < 4000 K
        @test partition(cc.irwintable, 2, 5000.0)[1] ≈ 50.89236524864765 rtol = 1e-12
        @test partition(cc.irwintable, 2, 20000.0) == (1.0, 0.0)
        @test neutralize(c, 1, 3e4, 1e15)[1] ≈ neutralize(c, 1, 3e4, 1e15, 0.3)[1] rtol = 2e-3   # the iteration is only converged to 1e-3
    end
end

@testset "Molecular equilibrium" begin
    dir = joinpath(REF, "molecules")
    # the calls of MOLEQ in a run of TLUSTY, in order: each starts from the pressures of the one before
    function calls(name)
        spec, kw = read(joinpath(dir, "$name.5"), Spec)
        abund = compose(spec; dir = REF, kw...)
        rows = [parse.(Float64, split(line)) for line in eachline(joinpath(dir, "$name.txt")) if !startswith(line, "#")]
        abund, rows
    end
    close(a, b) = isapprox(a, b; rtol = 1e-10, atol = 0)

    @testset "against TLUSTY: $name" for name in ("cwd", "cool")
        abund, rows = calls(name)
        @test length(abund.moleculetable) == 479 && abund.moleculetable.molecules[2].name == "H2"
        pressures = zeros(92)
        agree = trues(length(rows))
        for (k, row) in enumerate(rows)
            id, T, N, guess = row[1:4]
            m = associate(abund, Int(id), T, N, guess; pressures)
            ours = (m.elec, m.dens, m.mass, m.energy, m.entropy, m.atoms[1], m.ions[1], m.molecules[1], m.molecules[2],
                    m.atoms[6], m.atoms[8], m.atoms[26], m.ions[26])
            theirs = row[[5, 6, 7, 8, 9, 10, 11, 12, 13, 18, 19, 20, 21]]
            agree[k] = all(close.(ours, theirs))
            # H₂O, OH, CH and CO; TLUSTY keeps the densities of an earlier call for those of negligible pressure
            agree[k] &= all(iszero(m.molecules[j]) || close(m.molecules[j], row[c]) for (j, c) in zip(3:6, 14:17))
        end
        @test all(agree)
    end

    abund, rows = calls("cool")
    table = abund.moleculetable
    # the departures from charge conservation and from the abundances of the first 30 elements
    function laws(m)
        nuclei = [m.atoms[i] + m.ions[i] + m.doubles[i] for i in 1:92]
        charge = sum(m.ions) + 2 * sum(m.doubles)
        for (j, molecule) in enumerate(table.molecules), (e, n) in molecule.parts
            e == 99 ? (charge -= n * m.molecules[j]) : (nuclei[e] += n * m.molecules[j])
        end
        want = [1.0; abund.abundance[2:30, 1]]
        abs(charge / m.elec - 1), maximum(abs.(nuclei[1:30] ./ nuclei[1] ./ want .- 1))
    end

    @testset "conservation with the corrected behaviour" begin
        behaviour(DEFAULT_BEHAVIOUR) do
            for (T, N) in ((2500.0, 1e16), (3500.0, 1e17), (5000.0, 1e15), (8000.0, 1e13), (8900.0, 1e12))
                m = associate(abund, 1, T, N, 1e-4N)
                charge, elements = laws(m)
                @test charge < 1e-6 && elements < 1e-5
                # the solution does not depend on the starting guess
                again = associate(abund, 1, T, N, 1e-2N; pressures = fill(1.0, 92))
                @test again.elec ≈ m.elec rtol = 1e-8
            end
        end
        # TLUSTY drops the positive molecular ions from the balance of charge, and loses the doubly ionized atoms
        @test laws(associate(abund, 1, 3500.0, 1e17, 1e13))[1] > 5e-5
        hot = associate(abund, 1, 8000.0, 1e13, 1e9)
        @test maximum(hot.doubles[i] / (hot.atoms[i] + hot.ions[i] + hot.doubles[i]) for i in 2:30) > 0.5
    end

    @testset "errors" begin
        spec, kw = read(joinpath(dir, "cool.5"), Spec)
        @test_throws ArgumentError associate(compose(spec; dir = REF, kw..., molecules = false), 1, 5000.0, 1e15, 1e11)
        @test_throws ArgumentError compose(spec; dir = REF, kw..., moltable = :original)
        @test_throws DimensionMismatch associate(abund, 1, 5000.0, 1e15, 1e11; pressures = zeros(3))
    end
end

@testset "Molecules in the models" begin
    dir = joinpath(REF, "molecules")
    spec, kw = read(joinpath(dir, "cool.5"), Spec)
    function model(; extra...)
        k = (; kw..., extra...)
        abund = compose(spec; dir = REF, k...)
        atoms = assemble(spec; dir = REF, k...)
        solve(spec, atoms, abund, sample(spec, atoms; k...); k...), abund, atoms
    end
    within(x, y, tol) = all(isapprox.(x, y; rtol = tol, atol = 0))
    rows(name) = [split(line) for line in eachline(joinpath(dir, name)) if !startswith(line, "#")]
    runs = (("cool", (;)), ("convective", (; hmix = 1.0)))

    @testset "opacity against TLUSTY" begin
        tables = compose(spec; dir = REF, kw...).induced
        agree = map(rows("opacity.txt")) do row
            ν, T, ne, ah, ahe, h2, oh, ch, ray, h2m, sch, soh, h2h2, h2he, h2h, hhe = parse.(Float64, row)
            same(x, y) = isapprox(x, y; rtol = 1e-10, atol = 0)
            neutrals = Neutrals(0.0, 0.0, h2, oh, ch, true)
            ab0, ab1 = StellarAtmospheres.cool(behaviour(), ν, T, ne, ah, ahe, neutrals, tables, true, true, true, true, true, true, true)
            all((same(h2 * StellarAtmospheres.store(behaviour(), StellarAtmospheres.scatter(MolecularHydrogen(), ν)), ray),
                 same(absorb(MolecularAnion(), ν, T, ne, h2), h2m),
                 same(absorb(Methylidyne(), ν, T) * ch, sch),
                 same(absorb(Hydroxyl(), ν, T) * oh, soh),
                 same(absorb(tables.h2h2, ν, T, h2, h2), h2h2),
                 same(absorb(tables.h2he, ν, T, h2, ahe), h2he),
                 T > 2500 || same(absorb(tables.h2h, ν, T, h2, ah), h2h),     # above, TLUSTY repeats H₂-He
                 same(absorb(tables.hhe, ν, T, ah, ahe), hhe),
                 same(ab0, sch + soh), same(ab1, h2m + h2h2 + h2he + h2h + hhe)))
        end
        @test length(agree) == 140 && all(agree)
    end

    # SBFCH from a driver of the Fortran with its slip put right, which TLUSTY's models do not have. Both functions of the
    # Fortran give the cross-section times the partition function, to go with the number of molecules over that function
    @testset "CH and OH" begin
        behaviour(DEFAULT_BEHAVIOUR) do
            found = map(rows("bands.txt")) do row
                ν, T, σU = parse.(Float64, row[2:4])
                molecule = row[1] == "CH" ? Methylidyne() : Hydroxyl()
                σ, U = StellarAtmospheres.section(molecule, ν, T)
                same = isapprox(σ * U, σU; rtol = 1e-12, atol = 0) && absorb(molecule, ν, T) == σ
                (same, row[1] == "CH" && σU > 0, U == 0 || U > 100)
            end
            @test all(first, found) && count(r -> r[2], found) > 20 && all(last, found)
        end
        # TLUSTY takes the product with the number of molecules itself, and has no CH
        ν = 2.997925e18 / 3000
        σ, U = StellarAtmospheres.section(Hydroxyl(), ν, 4000.0)
        @test absorb(Hydroxyl(), ν, 4000.0) == σ * U > 100σ > 0
        @test absorb(Methylidyne(), ν, 4000.0) == 0
    end

    @testset "H₂⁻ and the tables" begin
        behaviour(DEFAULT_BEHAVIOUR) do
            light = 2.997925e18
            @test absorb(MolecularAnion(), light / 3000, 3000.0, 1e10, 1e15) == 0      # below the table
            @test absorb(MolecularAnion(), light / 2e5, 3000.0, 1e10, 1e15) == 0       # above it
            @test absorb(MolecularAnion(), light / 1e4, 3000.0, 1e10, 1e15) > 0
            tables = compose(spec; dir = REF, kw...).induced
            @test absorb(tables.h2h2, 1e16, 8000.0, 1e15, 1e15) ≈ exp(-50) * 1e30 / 2.6867774e19^2
            @test absorb(tables.h2h2, 1e14, 500.0, 1e15, 1e15) == 0
        end
        @test_throws ArgumentError StellarAtmospheres.cool(behaviour(), 1e14, 3000.0, 1e10, 1e15, 1e14,
                                                           Neutrals(0, 0, 1e12, 0, 0, true), nothing, true, true, true, true, true, true, true)
    end

    @testset "LTE-grey model against TLUSTY: $name" for (name, extra) in runs
        m, abund, _ = model(; extra...)
        r = read(joinpath(dir, "$name.7"), Model)
        given = compose(spec; dir = REF, kw...)
        @test (abund.wmm, abund.abundance) == (given.wmm, given.abundance)       # the model works on its own copy
        @test within(m.dm, r.dm, 1e-6) && within(m.temp, r.temp, 1e-6)
        @test within(m.elec, r.elec, 5e-6) && within(m.dens, r.dens, 1e-6)
        # with convection TLUSTY does not set the total particle density
        @test name == "cool" ? within(m.totn, r.totn, 1e-6) : all(iszero, r.totn) && all(>(0), m.totn)
        @test (m.popul .== 0) == (r.popul .== 0)
        @test within(m.popul[1, :], r.popul[1, :], 1e-6)
        # TLUSTY loses protons that are fewer than 1e-10 of the hydrogen to rounding, and with them the excited levels
        ionized = m.popul[end, :] .> 1e-10 .* m.popul[1, :]
        chosen = (r.popul .> 0) .& ionized'
        @test count(chosen) > 50 && within(m.popul[chosen], r.popul[chosen], 5e-6)
    end

    # 6000 K without molecules and without levels of helium, whose atoms still absorb and scatter
    @testset "helium without levels" begin
        warm, kw6 = read(joinpath(dir, "warm.5"), Spec)
        abund = compose(warm; dir = REF, kw6...)
        atoms = assemble(warm; dir = REF, kw6...)
        m = solve(warm, atoms, abund, sample(warm, atoms; kw6...); kw6...)
        r = read(joinpath(dir, "warm.7"), Model)
        @test all(within(getfield(m, k), getfield(r, k), 1e-6) for k in (:dm, :temp, :elec, :dens))
    end

    @testset "corrected behaviour: $name" for (name, extra) in runs
        behaviour(DEFAULT_BEHAVIOUR) do
            m, abund, _ = model(; extra...)
            cold = findall(<(abund.tmolim), m.temp)
            gas = [associate(abund, id, m.temp[id], m.totn[id], m.elec[id]) for id in cold]
            # every depth is in the equilibrium of its own temperature and density
            @test length(cold) > 60
            @test within(m.elec[cold], [g.elec for g in gas], 1e-9) && within(m.dens[cold], [g.dens for g in gas], 2e-5)
            # and the levels of hydrogen hold what is not in molecules
            @test within(vec(sum(m.popul; dims = 1))[cold], [g.atoms[1] + g.ions[1] for g in gas], 1e-4)
        end
    end

    @testset "errors" begin
        m, abund, atoms = model()
        f = sample(spec, atoms; kw...)
        @test_throws ArgumentError converge(Feautrier(), spec, atoms, abund, m, f)
        @test_throws ArgumentError linearize(Feautrier(), spec, atoms, abund, m, f)
    end
end

# rybicki.7 (3500 K) and mild.7 (5000 K) are TLUSTY's converged models with IFMOL = 1, IFRYB = 1
@testset "Molecules in the Rybicki scheme" begin
    dir = joinpath(REF, "molecules")
    function iterate_to(input; extra = (;), options...)
        spec, kw = read(joinpath(dir, input), Spec)
        k = (; kw..., rybicki = :simple, extra...)
        abund = compose(spec; dir = REF, k...)
        atoms = assemble(spec; dir = REF, k...)
        freq = sample(spec, atoms; k...)
        start = solve(spec, atoms, abund, freq; k...)
        converge(Rybicki(), spec, atoms, abund, start, freq; k..., options...), (; spec, atoms, abund, freq, kw = k)
    end
    largest(m, r, f, ids = eachindex(r.dm)) = maximum(abs.(getfield(m, f)[ids] ./ getfield(r, f)[ids] .- 1))
    # the flux that the model carries at the midpoints of its depths, over that of the star
    function flux(m, p)
        table = StellarAtmospheres.tabulate(p.atoms, p.freq)
        rad, χ = StellarAtmospheres.trace(Feautrier(), p.spec, p.atoms, table, m; p.kw..., p.abund)
        F = constants().SIG4P * p.spec.object.teff^4
        [sum(p.freq.w[j] * (rad.fK[j, d+1] * rad.J[j, d+1] - rad.fK[j, d] * rad.J[j, d]) /
             ((χ[j, d] / m.dens[d] + χ[j, d+1] / m.dens[d+1]) / 2 * (m.dm[d+1] - m.dm[d])) for j in eachindex(p.freq.w)) / F
         for d in 1:length(m.dm)-1]
    end

    @testset "against TLUSTY: $name" for (input, name, steps) in (("rybicki.5", "rybicki", 22), ("mild.5", "mild", 26))
        c, p = iterate_to(input)
        r = read(joinpath(dir, "$name.7"), Model)
        @test c.converged && length(c.history) <= steps
        @test largest(c.model, r, :temp) < 3e-5 && largest(c.model, r, :dens) < 5e-5
        @test largest(c.model, r, :elec) < 5e-4 && largest(c.model, r, :totn) < 5e-4
        floor = 1e-6 .* maximum(r.popul; dims = 1)
        @test all(isapprox.(c.model.popul, r.popul; rtol = 3e-3, atol = 0) .| (abs.(c.model.popul .- r.popul) .< floor))
        # the composition that is given stays as it is
        @test p.abund.wmm == compose(p.spec; dir = REF, p.kw...).wmm
    end

    # TLUSTY's iterations with convection and molecules diverge: its relative changes of the first three
    @testset "convection" begin
        c, _ = iterate_to("rybicki.5"; extra = (; hmix = 1.0), niter = 3)
        @test !c.converged
        @test all(isapprox.([h.change for h in c.history], [6.07e-2, 0.712, 3.8]; rtol = 2e-2))
    end

    @testset "corrected behaviour" begin
        behaviour(DEFAULT_BEHAVIOUR) do
            c, p = iterate_to("rybicki.5")
            @test c.converged
            # the model carries the flux of the star; TLUSTY's, with the molecules of a gas 1% hotter in the radiative
            # equilibrium, carries 1.7% more in the upper layers. Its OH opacity is also far larger
            @test all(f -> abs(f - 1) < 3e-3, flux(c.model, p))
            r = read(joinpath(dir, "rybicki.7"), Model)
            upper = 1:30
            @test largest(c.model, r, :temp, upper) < 6e-3
            # the mean mass is that of the gas with its molecules
            @test largest(c.model, r, :dens, upper) > 0.1
            # above 5000 K the extrapolation of temperatures crosses the limit of the molecules
            # its grey start counts the Rayleigh scattering in the mean, from which it takes more than the 30 iterations
            # that are the default
            c5, p5 = iterate_to("mild.5"; niter = 40)
            @test c5.converged
            @test all(f -> abs(f - 1) < 5e-3, flux(c5.model, p5))     # worst where the temperature jumps
        end
    end
end

@testset "Level populations" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
    a = assemble(spec; dir = REF)
    abund = compose(spec)
    @testset "occupation probability" begin
        wn, corr = occupy(1e10, 3e4)
        @test length(wn) == StellarAtmospheres.MAXLEVEL
        @test all(0 .<= wn .<= 1)
        @test issorted(wn; rev = true)                       # higher levels are dissolved first
        @test occupy(1e14, 3e4)[1][10] < wn[10]          # more dissolved at higher density
        @test occupy(1.0, corr, 1e10, 1.0) ≈ occupy(1e10, 3e4)[1][1] rtol = 1e-12
    end
    @testset "against TLUSTY" begin
        # blocks of the hhe LTE-grey run: H depth T ne heavy, then the arrays N W S P (and U)
        lines = readlines(joinpath(REF, "hhe", "populations.txt"))
        filter!(l -> !startswith(l, "#"), lines)
        @test length(lines) == 6 * 8
        for k in 1:6:length(lines)
            h = split(lines[k])
            id = parse(Int, h[2]); T, ne, heavy = parse.(Float64, h[3:5])
            arr = Dict(l[1] => parse.(Float64, split(l)[2:end]) for l in lines[k+1:k+5])
            wop, wn = weigh(a, ne, T)
            sbf, usum, g = balance(a, ne, T, wn)
            pop = populate(a, abund, id, ne, T, heavy)
            @test wn ≈ arr['N'] rtol = 1e-12
            @test wop ≈ arr['W'] rtol = 1e-12
            @test sbf ≈ arr['S'] rtol = 1e-12
            @test usum ≈ arr['U'] rtol = 1e-10
            @test pop ≈ arr['P'] rtol = 1e-9
        end
    end
    @testset "conservation" begin
        # the populations of each atom, plus the upper sums, add up to its abundance
        T, ne, heavy = 3.0e4, 1.0e12, 1.0e15
        pop = populate(a, abund, 5, ne, T, heavy)
        wop, wn = weigh(a, ne, T)
        sbf, usum, _ = balance(a, ne, T, wn)
        for atom in (1, 2)
            ions = filter(i -> a.ions[i].atom == atom, eachindex(a.ions))
            top = a.ions[last(ions)].nnext
            lowest = a.ions[first(ions)].nfirst
            upper = sum(ne * usum[k] * pop[a.ions[k].nnext] for k in ions)
            @test sum(pop[lowest:top]) + upper ≈ heavy / abund.ytot[5] * abund.abundance[atom, 5] rtol = 1e-10
        end
    end
end

@testset "Continuum opacity" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
    a = assemble(spec; dir = REF)
    abund = compose(spec)
    @testset "cross-sections" begin
        @test correct(Gaunt(1), 3.3e15) ≈ 0.8 rtol = 0.2
        @test correct(Gaunt(11), 1e15) == 1.0
        @test absorb(Hephot(1, 0, 1), 6e15) ≈ 7.2e-18 rtol = 0.01          # He I ground state near its threshold
        @test absorb(Hephot(1, 0, 1), 1e15) == 0.0                         # below the edge
        @test absorb(Hephot(1, 3, 4), 1e15) > 0                            # hydrogenic for l > 2
        k = findfirst(t -> !isline(t) && t.data.xsection == Hydrogenic(true) && t.lower == 1, a.transitions)
        @test absorb(a, k, 3.0e15) == 0.0                 # no extrapolation below the edge
        @test absorb(a, k, 4.0e15) ≈ 2.815e29 / 4.0e15^3 * correct(Gaunt(1), 4.0e15) rtol = 1e-12
        @test_throws ArgumentError absorb(a, findfirst(isline, a.transitions), 1e15)
        # the fits and their limits
        @test absorb(Peach(2.0, 3.0, 0.4, 0.0), 0.5) ≈ 3.0 * 0.25 * (0.4 + 0.5 * 0.6) * 1e-18 rtol = 1e-14
        @test absorb(Henry(2.0, 3.0, 0.7, 0.2), 1.0) ≈ 3.0 * (0.2 + 0.7 - 0.4 + 1.0 + 0.2 - 0.7) * 1e-18 rtol = 1e-14
        @test absorb(Verner(), 1, 1, 3.3e15) ≈ 6.3e-18 rtol = 0.01          # hydrogen ground state
        @test absorb(Verner(), 2, 2, 1.4e16) ≈ 1.6e-18 rtol = 0.2           # He II ground state, 4 times the threshold
        @test_throws ArgumentError absorb(Verner(), 15, 1, 1e16)
        @test correct(Werner(), 1, 3.3e15) ≈ 0.8 rtol = 0.2
        @test correct(Werner(), 4, 1e15) == 1.0
        @test absorb(Koester(1), 7.0, 2, 3e15) == absorb(Hephot(1, 3, 2), 3e15)   # hydrogenic for l > 2
        @test_throws ArgumentError absorb(Koester(1), 1.0, 4, 3e15)
        gf = fit(3e4)
        @test correct(gf, 0.5) ≈ correct(gf, 0.5001) rtol = 1e-3
        @test correct(gf, 10.0) == gf[7]
    end
    @testset "against TLUSTY" begin
        lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "opacity.txt")))
        ν = parse.(Float64, split(lines[1])[2:end])
        w = parse.(Float64, split(lines[2])[2:end])
        @test length(ν) == length(w) == 128
        @test length(lines) == 2 + 4 * 6
        for k in 3:4:length(lines)
            h = split(lines[k])
            id = parse(Int, h[2])
            T, ne, rho, opros, oppla = parse.(Float64, h[3:7])
            ref = Dict(l[1] => parse.(Float64, split(l)[2:end]) for l in lines[k+1:k+3])
            wop, wn = weigh(a, ne, T)
            sbf, _, g = balance(a, ne, T, wn)
            pop = populate(a, abund, id, ne, T, rho / abund.wmm[id])
            c = absorb(a, ν, T, ne, pop, wop, wn, g, sbf; irsct = true, irsche = true, iophem = true)
            @test c.abso ≈ ref['A'] rtol = 1e-9
            @test c.emis ≈ ref['E'] rtol = 1e-9
            @test c.scat ≈ ref['C'] rtol = 1e-9
            ross, planck = average(ν, w, c, T)
            @test ross ≈ opros rtol = 1e-9
            @test planck ≈ oppla rtol = 1e-9
        end
    end
    @testset "cross-sections against TLUSTY" begin
        # SIGK of TLUSTY for the transitions of this model, as it is, and with the switch and parameters replaced
        variants = Dict(
            2 => Peach(1.5, 6.0, 0.4, 0.0), 3 => Peach(1.5, 6.0, 0.4, 1500.0), 4 => Peach(1.5, 6.0, 0.4, 1.2e15),
            5 => Henry(2.0, 6.0, 1.1, 0.3), 6 => Butler(-39.5, 2.4, -0.3), 7 => Verner(),
            8 => Detailed((-1.0, -2.5, 0.4, -0.05, 0.003, -0.0002)), 9 => Werner())
        function replaced(itr, v)
            tr = a.transitions[itr]
            d = tr.data
            xsection = v == 10 ? (d.xsection isa Helium ? Koester(d.xsection.s) : Helium(Int(d.xsection.exact))) : variants[v]
            nd = ContinuumData(d.lower, d.upper, d.mode, xsection, d.collision, d.linear, d.σ₀, d.ν, d.νcut, d.tables)
            trs = copy(a.transitions)
            trs[itr] = StellarAtmospheres.Transition(tr.ion, tr.lower, tr.upper, tr.mode, tr.f, tr.σ₀, tr.c₀, tr.collision, tr.ν,
                                                     tr.νcut, tr.points, tr.profile, tr.exact, tr.sampling, nd)
            StellarAtmospheres.Atoms(a.ions, a.levels, trs, a.ihydpr, a.irwin, a.irwintable)
        end
        lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "crosssection.txt")))
        @test length(lines) > 400
        bad = 0
        for l in lines
            itr, v, mode = parse.(Int, split(l)[1:3])
            ν, σ = parse.(Float64, split(l)[4:5])
            σj = absorb(v == 1 ? a : replaced(itr, v), itr, ν, mode)
            bad += !isapprox(σj, σ; rtol = 1e-12, atol = 0)
        end
        @test bad == 0
        @test Set(parse(Int, split(l)[2]) for l in lines) == Set(1:10)
    end
    @testset "H⁻" begin
        c = 2.99792458e17
        @test interpolate(2.5, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == 6.5 == interpolate(2.5, [3.0, 2.0, 1.0], [9.0, 4.0, 1.0])
        @test interpolate(4.0, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == 14.0 && interpolate(0.0, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == -2.0   # extrapolation
        @test absorb(AnionBoundFree(), c / 900.0) ≈ 39.77e-18 rtol = 1e-6          # a point of the table
        @test absorb(AnionBoundFree(), c / 1700.0) == 0.0 == absorb(AnionBoundFree(), 1e14)         # beyond the threshold at 1643.91 nm
        @test 1e-17 < absorb(AnionBoundFree(), c / 850.0) < 5e-17                  # the maximum near 850 nm
        @test absorb(AnionFreeFree(), 1e17, c / 5000.0, 5040.0) > absorb(AnionFreeFree(), 1e17, c / 1000.0, 8000.0) > 0
        @test absorb(Anion(), c / 500.0, 10000.0, 1e14, 1e17) > 0
        wop, wn = weigh(a, 1e12, 15000.0)
        sbf, _, g = balance(a, 1e12, 15000.0, wn)
        pop = populate(a, abund, 1, 1e12, 15000.0, 1e13)
        ν = [3e14, 1e15, 3e15]
        base = absorb(a, ν, 15000.0, 1e12, pop, wop, wn, g, sbf)
        withhm = absorb(a, ν, 15000.0, 1e12, pop, wop, wn, g, sbf; iophmi = true)
        ah = pop[a.ions[findfirst(i -> i.atom == 1 && i.iz == 1, a.ions)].nfirst]
        @test withhm.abso - base.abso ≈ [absorb(Anion(), f, 15000.0, 1e12, ah) * (1 - exp(-constants().HK * f / 15000.0)) for f in ν] rtol = 1e-9
        @test withhm.scat == base.scat
        # the H⁻ opacity is ignored above 20000 K
        @test absorb(a, ν, 25000.0, 1e12, pop, wop, wn, g, sbf; iophmi = true).abso == absorb(a, ν, 25000.0, 1e12, pop, wop, wn, g, sbf).abso
    end
    @testset "cross-section table" begin
        ν = [3e14, 1e15, 3e15, 6e15, 2e16]
        table = tabulate(a, ν)
        @test table.ν == ν && size(table.σ) == (length(ν), length(table.transitions))
        @test table.transitions == [k for (k, t) in enumerate(a.transitions) if !isline(t) && t.mode != 0]
        for (j, k) in enumerate(table.transitions)
            t = a.transitions[k]
            if a.levels[t.lower].mode isa MergedLevel                      # depends on the depth
                @test iszero(table.σ[:, j])
            else
                pseudo = abs(t.mode) in (5, 15) ? 1 : 0
                @test table.σ[:, j] == [f < t.νcut ? 0.0 : StellarAtmospheres.store(behaviour(), absorb(a, k, f, pseudo)) for f in ν]
            end
        end
        @test table.σ != behaviour(() -> tabulate(a, ν), Corrected()).σ     # built with one behaviour and keeping it
        # one table serves all depths
        for (T, ne) in ((15000.0, 1e12), (40000.0, 1e14))
            wop, wn = weigh(a, ne, T)
            sbf, _, g = balance(a, ne, T, wn)
            pop = populate(a, abund, 1, ne, T, 10ne)
            c, d = absorb(a, table, T, ne, pop, wop, wn, g, sbf), absorb(a, ν, T, ne, pop, wop, wn, g, sbf)
            @test c.abso == d.abso && c.emis == d.emis && c.scat == d.scat
        end
    end
end

@testset "Frequency grid" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
    a = assemble(spec; dir = REF)
    f = sample(spec, a)
    ops = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "opacity.txt")))
    ν = parse.(Float64, split(ops[1])[2:end])
    w = parse.(Float64, split(ops[2])[2:end])
    ref = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "frequencies.txt")))
    g = [split(l) for l in ref if startswith(l, "G")]
    @testset "against TLUSTY" begin
        @test length(f) == 128
        @test f.ν == ν
        @test f.w ≈ w rtol = 1e-13
        @test f.index == [parse(Int, x[3]) for x in g]
        @test f.wch ≈ [parse(Float64, replace(x[4], "D" => "e")) for x in g] rtol = 1e-13
        @test f.level == parse.(Int, split(only(filter(l -> startswith(l, "L"), ref))[2:end]))
        for l in ref
            startswith(l, "R") || continue
            k, i0, i1 = parse.(Int, split(l[2:end]))
            @test f.range[k] == (i0 == 0 ? (1:0) : i0:i1)
        end
    end
    @testset "properties" begin
        @test issorted(f.ν; rev = true)
        @test f.ν[1] == 8e11 * 35000
        @test sum(f.w) ≈ f.ν[1] - f.ν[end] rtol = 1e-6          # the weights integrate a constant
        @test all(isline(t) == isempty(f.range[k]) for (k, t) in enumerate(a.transitions))
        @test sample(a, 35000.0; nfread = 50).ν == f.ν
        @test_throws ArgumentError sample(a, 35000.0; nfread = 0)
        for kw in ((ntail = -1,), (ntail = -41, Δνtail = 0.25), (icompt = true,))
            h = sample(a, 35000.0; nfread = 50, kw...)
            @test issorted(h.ν; rev = true)
            @test h.ν[1] == 8e11 * 35000 && length(h) > 40
        end
        @test f.continuum == 128 && f.order == 1:128 && all(isempty, f.span)
    end

    lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "lines.txt")))
    row(tag) = [split(l)[2:end] for l in lines if startswith(l, tag * " ")]
    nl = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec).spec
    b = assemble(nl; dir = REF)
    h = sample(nl, b)
    # among sampled points a superline reaches from below the edge of its level to the lower end of the line before it
    @testset "marks of superlines" begin
        S = StellarAtmospheres
        marks, bottom = S.mark(b, [1, 2], fill(1e-3, 4), 35000.0, 0.0)
        superlines = findall(t -> abs(t.mode) == 2, b.transitions)
        @test length(superlines) == 3
        for k in superlines
            edge = b.transitions[S.seek(b, b.transitions[k].lower)].ν
            top, low = filter(m -> m.k == k, marks)
            @test top.ν == S.spell(S.behaviour(), S.SAMPLING_BELOW) * edge
            @test low.ν == bottom[k] == last(S.locate(b, k - 1, 35000.0, 0.0))
        end
    end
    @testset "lines against TLUSTY" begin
        p = row("P")
        @test length(h) == length(p) == 3146 && h.continuum == 128
        @test h.ν ≈ [parse(Float64, x[2]) for x in p] rtol = 1e-15
        @test all(isapprox.(h.w, [parse(Float64, x[3]) for x in p]; rtol = 1e-12))
        @test StellarAtmospheres.linearize(b, h) == parse.(Int, only(row("E")))
        R = [parse.(Int, x) for x in row("R")]
        @test [k for (k, t) in enumerate(b.transitions) if isline(t) && t.mode != 0] == first.(R)
        for (k, i0, i1, k0, k1) in R
            @test h.range[k] == i0:i1 && h.span[k] == k0:k1
        end
        over = zeros(Int, length(h))           # the lines that act at each point, other than the point's own
        for (k, t) in enumerate(b.transitions), ij in h.order[h.span[k]]
            ij in h.range[k] || (over[ij] += 1)
        end
        @test maximum(over) == parse(Int, only(only(row("O"))))
        @test issorted(h.ν[h.order]; rev = true)
        for (tag, kw) in (("G1", (ntail = -1,)), ("G2", (ntail = -41, Δνtail = 0.25)))
            @test sample(a, 35000.0; nfread = 50, kw...).w ≈ parse.(Float64, only(row(tag))) rtol = 1e-13
        end
    end

    @testset "points of lines" begin
        sampling(scheme, n, xmax) = Sampling(false, scheme, n, xmax, 26250.0, nothing)
        space, spread = StellarAtmospheres.space, StellarAtmospheres.spread
        @test space(sampling(1, 5, -4.0)) == space(sampling(2, 5, -4.0)) == [-4.0, -2.0, 0.0, 2.0, 4.0]
        x = space(sampling(3, 9, -12.0))
        @test x == -reverse(x) && x[end] == 12 && diff(x[5:end]) ≈ [2, 2, 4, 4]   # the steps double outwards
        @test_throws ArgumentError space(sampling(3, 8, -12.0))
        @test_throws ArgumentError space(sampling(3, 11, -12.0))
        @test spread(sampling(1, 3, -2.0), 100.0, 3.0) == [106.0, 100.0, 94.0]
        # a superline whose three intervals end below the series limit, after their last steps have been shrunk, and one
        # whose intervals reach the limit
        s = Superline((3, 3, 3), (1.0, 1.0, 1.0), 4)
        low = spread(s, 100.0, 1.0, 105.5)
        @test low[1] == 105.5 && low[end] == 100 && length(low) == 3 + 3 + 3 + 4 - 2
        @test issorted(low; rev = true)
        high = spread(s, 100.0, 1.0, 103.5)
        @test high[1] == 103.5 && high ≈ [103.5, 103 + 1 / 3, 103 + 1 / 6, 103, 102, 101, 100, 100]
        # the microturbulent velocity widens the lines, in km/s below 1000 and in cm/s above
        v = sample(nl, b; ξ = 10.0)
        @test v.ν == sample(nl, b; ξ = 1.0e6).ν && v.ν[v.continuum+1] > h.ν[h.continuum+1]
        @test_throws ArgumentError sample(nl, b; scattering = true)
        @test_throws ArgumentError sample(nl, b; νcmax = 1.0, cνmax = 1.0)     # lines above the continuum grid
        behaviour(Corrected()) do
            c = sample(nl, b)
            @test length(c) == 3146 && allunique(c.ν)           # TLUSTY has the first point of a superline twice
        end
    end
end

@testset "Line profiles" begin
    rows = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "profiles.txt")))
    row(tag) = [parse.(Float64, split(l)[2:end]) for l in rows if startswith(l, tag * " ")]
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)         # the model that TLUSTY starts from
    nd = length(model.dm)
    profiles = tabulate(spec, a, abund, model, freq; kw...)
    # the entry of the line k at its own point ij
    entry(p, k, ij) = only(e for e in p.start[ij]:p.start[ij+1]-1 if p.transitions[p.line[e]] == k)
    @testset "Voigt function" begin
        integral(a, v, h = 1e-3) = a / π * h * sum(exp(-y^2) / ((v - y)^2 + a^2) for y in -10:h:10)
        for (v, α) in ((0.0, 0.1), (1.0, 0.5), (3.0, 1.0), (6.0, 0.1))
            @test StellarAtmospheres.convolve(v, α) ≈ integral(α, v) rtol = 1e-5
        end
    end
    @testset "against TLUSTY" begin
        @test length(profiles.transitions) == 137
        P = row("P")
        @test length(P) == 804
        @test all(isapprox(profiles.σ[entry(profiles, Int(k), Int(ij)), Int(id)], φ; rtol = 2e-7, atol = 1e-37)
                  for (k, ij, id, φ) in P)
        sources = StellarAtmospheres.choose(spec; bergfc = 1.0, ifmoff = false, hminus = true, heminus = true, rayleighH = true,
                                            rayleighHe = true, h2plus = true)
        χ, η, _ = StellarAtmospheres.opacify(a, tabulate(a, freq), model; profiles, sources...)
        J = solve(Feautrier(), spec, a, model, freq; kw...).J
        O = row("O")
        @test length(O) > 900
        @test all(isapprox(χ[Int(ij), Int(id)], x; rtol = 1e-7) for (ij, id, x, _, _) in O)
        @test all(isapprox(η[Int(ij), Int(id)], x; rtol = 1e-7) for (ij, id, _, x, _) in O)
        @test all(isapprox(J[Int(ij), Int(id)], x; rtol = 1e-7) for (ij, id, _, _, x) in O)
    end
    @testset "overlapping lines" begin
        @test size(profiles.σ) == (length(profiles.line), nd) && all(>=(0), profiles.σ[:, end])
        acting = diff(profiles.start)
        @test sum(acting) == sum(length(freq.span[k]) for k in profiles.transitions) == length(profiles.line)
        @test maximum(acting) == 8 && all(iszero, acting[1:1])
    end
    @testset "equal frequencies" begin
        # a merged superline has one frequency twice, and with this velocity the sort puts its two points the other way
        f = sample(spec, a; kw..., ξ = 10.0)
        @test all(issubset(f.range[k], view(f.order, f.span[k])) for k in profiles.transitions)
    end
    @testset "interpolated continua" begin
        table, exact = tabulate(a, freq), tabulate(a, freq; bfinterp = false)
        c = freq.continuum
        @test table.σ[1:c, :] == exact.σ[1:c, :] && table.rayleigh[1:c, :] == exact.rayleigh[1:c, :]
        @test table.σ[c+1:end, :] != exact.σ[c+1:end, :]
        # each line point lies on the straight line between the continuum points around it
        for ij in (c + 1, length(freq))
            i = findlast(>=(freq.ν[ij]), freq.ν[1:c])
            x = (freq.ν[ij] - freq.ν[i+1]) / (freq.ν[i] - freq.ν[i+1])
            @test table.σ[ij, :] ≈ x .* table.σ[i, :] .+ (1 - x) .* table.σ[i+1, :]
        end
    end
    @testset "behaviour" begin
        behaviour(Corrected()) do
            c = tabulate(spec, a, abund, model, freq; kw...)
            # apart from the superlines, only He II lines differ by more than rounding, where TLUSTY keeps a stale
            # core-to-wing crossover
            differ = [e for e in eachindex(c.line) if !isapprox(c.σ[e, :], profiles.σ[e, :]; rtol = 1e-6)]
            lines = filter(k -> a.transitions[k].data.superline === nothing, unique(c.transitions[c.line[differ]]))
            @test !isempty(lines) && all(k -> a.ions[a.transitions[k].ion].label == "He 2", lines)
        end
    end
    chosen = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "selection.txt")))
    values(tag) = [parse.(Float64, split(l)[2:end]) for l in chosen if startswith(l, tag * " ")]
    @testset "merged superlines" begin
        superlines = [k for k in profiles.transitions if a.transitions[k].data.superline !== nothing]
        @test length(superlines) == 3
        # TLUSTY never stores their distribution functions, which the default behaviour does
        stored(p, k) = [p.σ[entry(p, k, ij), id] for ij in freq.range[k], id in 1:nd]
        @test all(k -> maximum(stored(profiles, k)) < 2e-35, superlines)
        fixed = behaviour(() -> tabulate(spec, a, abund, model, freq; kw...), Corrected())
        S = values("S")
        @test length(S) == 144
        # the mesh ends just below the series limit here, and at it in TLUSTY, whose 0.999999999 is single precision
        @test all(isapprox(fixed.σ[entry(fixed, Int(k), Int(ij)), Int(id)], φ; rtol = 1e-4, atol = 1e-34)
                  for (k, ij, id, φ) in S)
        @test all(k -> issorted(stored(fixed, k)[1:end-1, 35]), superlines)     # a distribution function
    end
    # on a grid of opacity sampling a merged superline is summed at the points themselves, and the neutrals dissolve its
    # upper levels as they do elsewhere
    @testset "sampled superlines" begin
        S = StellarAtmospheres
        k = findfirst(t -> S.isline(t) && t.data.superline !== nothing, a.transitions)
        ν = freq.ν[freq.range[k]]
        popul = copy(model.popul)
        popul[a.ions[1].nfirst, :] .= 1e18           # H I
        crowded = Model(model, popul)
        φ(b, m) = behaviour(b) do
            run = S.prepare(spec, abund, m; ξ = 0.0, bergfc = 1.0)
            S.shape(S.Sampled(Int[], Int[], 0.0, 0.0, 0.0), a.transitions[k].data.superline, a, k, ν, run)
        end
        thin, dense = φ(Tlusty302(), model), φ(Tlusty302(), crowded)
        @test size(dense) == (length(ν), nd) && all(dense .<= thin) && sum(dense) < 0.99 * sum(thin)
        @test φ(Tlusty208(), crowded) == φ(Tlusty208(), model)
    end
    @testset "line selection" begin
        expected(i0, i1) = i0 == 0 ? (1:0) : Int(i0):Int(i1)
        selected, kept = select(Feautrier(), spec, a, model, freq, profiles; kw...)
        @test all(selected.range[Int(k)] == expected(i0, i1) for (k, i0, i1) in values("L"))
        @test length(kept.transitions) == 137 && count(selected.range .!= freq.range) == 8
        changed = Dict(Int(ij) => w for (ij, w) in values("W"))
        @test all(isapprox(selected.w[ij], get(changed, ij, freq.w[ij]); rtol = 1e-12) for ij in eachindex(freq.w))
        @test count(==(0), selected.w) == 48
        @test sum(diff(kept.start)) == sum(length(selected.span[k]) for k in kept.transitions) == length(kept.line)
        sources = StellarAtmospheres.choose(spec; bergfc = 1.0, ifmoff = false, hminus = true, heminus = true, rayleighH = true,
                                            rayleighHe = true, h2plus = true)
        χ, _, _ = StellarAtmospheres.opacify(a, tabulate(a, selected), model; profiles = kept, sources...)
        J = solve(Feautrier(), spec, a, model, selected; profiles = kept, kw...).J
        O = values("O")
        @test length(O) == 96
        @test all(isapprox(χ[Int(ij), Int(id)], x; rtol = 1e-7) for (ij, id, x, _) in O)
        @test all(isapprox(J[Int(ij), Int(id)], x; rtol = 1e-7) for (ij, id, _, x) in O)
        # raised thresholds, so that lines are dropped too
        selected, kept = select(Feautrier(), spec, a, model, freq, profiles; strength1 = 0.15, strength2 = 0.4, kw...)
        @test all(selected.range[Int(k)] == expected(i0, i1) for (k, i0, i1) in values("l"))
        @test length(kept.transitions) == 137 - 51
        total, zeros_ = only(values("m"))
        @test sum(selected.w) ≈ total rtol = 1e-12
        @test count(==(0), selected.w) == zeros_
    end
end

@testset "LTE-grey model" begin
    @testset "functions" begin
        @test integrate(0.5) ≈ 0.5597736 rtol = 1e-6
        @test integrate(2.0) ≈ 0.04890051 rtol = 1e-6
        @test approximate(1000.0) == 0.71044609
        q = approximate.([0.01, 0.1, 1.0, 10.0])
        @test issorted(q) && 0.57 < q[1] && q[end] < 0.7105
        x = collect(0.0:0.5:4.0)
        @test interpolate(x, x .^ 2, [0.25, 1.3, 3.9], 3) ≈ [0.0625, 1.69, 15.21]
        @test interpolate(x, 10.0 .^ x, [1.25, 2.2], 3; logy = true) ≈ [10.0^1.25, 10.0^2.2] rtol = 1e-5
    end
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
    a = assemble(spec; dir = REF)
    abund = compose(spec)
    f = sample(spec, a)
    m = solve(spec, a, abund, f)
    # the LTE-grey model that an input file and its keywords describe
    function grey(spec, kw; dir = REF, extra...)
        k = (; kw..., extra...)
        a = assemble(spec; dir, k...)
        solve(spec, a, compose(spec; dir, k...), sample(spec, a; k...); k...)
    end
    @testset "keywords" begin
        # the defaults in the signatures are those of the keyword table: passing them changes nothing
        declared(f, types...) = [k for m in methods(f, types) for k in Base.kwarg_decl(m) if haskey(StellarAtmospheres.KEYWORD_DEFAULTS, k)]
        defaults(names) = (; (k => StellarAtmospheres.KEYWORD_DEFAULTS[k] for k in names)...)
        names = unique(vcat(declared(assemble, typeof(spec)), declared(compose, typeof(spec)), declared(sample, typeof(spec), typeof(a)),
                            declared(solve, typeof(spec), typeof(a), typeof(abund), typeof(f))))
        @test length(names) > 40
        d = defaults(names)
        m2 = grey(spec, d)
        @test (m2.dm, m2.temp, m2.elec, m2.dens, m2.popul) == (m.dm, m.temp, m.elec, m.dens, m.popul)
        @test sample(spec, a; d...).ν == f.ν
        # keywords that a function does not use are ignored, so a whole keyword file can be passed on
        @test solve(spec, a, abund, f; parse(Keywords, "IFRYB=1 ITEK=40 IACC=40")...).temp == m.temp
        # a keyword changes the model
        @test solve(spec, a, abund, f; τₙ = 100.0).dm[end] < m.dm[end]
        @test solve(spec, a, abund, f; albedo = 0.5).temp != m.temp
        @test length(solve(spec, a, abund, f; nd = 40).temp) == 40
    end
    @testset "against TLUSTY" begin
        ref = [parse.(Float64, split(l)[2:end]) for l in readlines(joinpath(REF, "hhe", "ltegrey.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test count(m) == length(ref) == 70
        @test m.dm ≈ col(1) rtol = 1e-9
        @test m.temp ≈ col(2) rtol = 1e-12
        @test m.elec ≈ col(3) rtol = 1e-9
        @test m.dens ≈ col(4) rtol = 1e-9
        @test m.totn ≈ col(5) rtol = 1e-9
        @test size(m.popul) == (length(a.levels), 70)
        @test all(>(0), m.popul)
        @test issorted(m.dm) && issorted(m.temp)
    end
    @testset "CODATA constants" begin
        # the model with CODATA constants differs from the one with TLUSTY's constants by the differences of the constants
        m2 = constants(() -> solve(spec, a, abund, f), Constants())
        @test m2.dm ≈ m.dm rtol = 2e-3
        @test m2.temp ≈ m.temp rtol = 2e-3
        @test m2.elec ≈ m.elec rtol = 2e-2
        @test constants() == Constants(:tlusty)                        # the global set was not changed
    end
    @testset "convection" begin
        # thermodynamics and mixing length, against values from the equations
        @test solve(0.0 + 1e-3, 2.0, 0.5) * (2.0 + solve(1e-3, 2.0, 0.5) + 1e-3 * solve(1e-3, 2.0, 0.5)^2) ≈ 0.5 rtol = 1e-9
        @test solve(5.0, 0.3, 0.02) * (0.3 + solve(5.0, 0.3, 0.02) + 5.0 * solve(5.0, 0.3, 0.02)^2) ≈ 0.02 rtol = 1e-9
        cc = compose(read(joinpath(REF, "hhe", "hhe115conv.5"), Spec).spec; dir = REF)
        g = differentiate(cc, 52, 12000.0, 5e3, 1e-3)
        @test 0.0 < g.grdadb < 0.4 && g.heatcp > 0 && g.dlrdlt < 0 && g.rho > 0
        @test differentiate(cc, 52, 12000.0, 5e3, 1e-3; ifentr = false).grdadb ≈ g.grdadb rtol = 5e-2      # the energy and entropy routes agree
        mixl(delta; hmix = 1.0) = mix(cc, 52, 12000.0, 5e3, 5e3, 1e-3, 100.0, delta; hmix, grav = 1e4, flux = 1e10, aconml = 1 / 8, bconml = 1 / 2, cconml = 16.0)
        @test mixl(0.1).flxcnv == 0 == mixl(0.1; hmix = -1.0).flxcnv                                   # stable layers carry no convective flux
        @test mixl(0.9).flxcnv > 0 && mixl(0.9).vconv > 0
        @test mixl(0.9; hmix = 2.0).flxcnv > mixl(0.9; hmix = 1.0).flxcnv                              # a longer mixing length carries more
        @test_throws ArgumentError energize(compose(read(joinpath(REF, "hhe", "hhe115conv.5"), Spec).spec), 12000.0, 1e15, 1e14, 1e14, 1e14, fill(0.5, 30, 2))

        # a model with a weakly convective layer
        cs, ckw = read(joinpath(REF, "hhe", "hhe115conv.5"), Spec)
        cm = grey(cs, ckw)
        ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", "ltegreyconv.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test count(cm) == length(ref) == 70
        # TLUSTY itself changes at this level when it is compiled differently: the cubic of the gradient is ill conditioned
        @test cm.dm ≈ col(2) rtol = 2e-4
        @test cm.temp ≈ col(3) rtol = 1e-4
        @test cm.elec ≈ col(4) rtol = 2e-4
        @test cm.dens ≈ col(5) rtol = 2e-4
        # the convective correction to the radiative-equilibrium temperature (column 8) is small and heats layers 46 to 70 only
        shift = cm.temp ./ col(8) .- 1
        @test maximum(shift) > 5e-5 && all(>(-1e-9), shift) && all(abs.(shift[1:44]) .< 1e-9)
        # the upper levels of He II are negligible in the surface layers, at the same depths as in TLUSTY
        @test all(>=(0), cm.popul) && count(==(0), cm.popul) == 726 && issorted(cm.temp)
    end
    @testset "H⁻ opacity below 20000 K" begin
        # TLUSTY 208 with the default IOPHMI = 1: the surface layers are at 9300 K
        hs, hkw = read(joinpath(REF, "hhe", "hhe115hm.5"), Spec)
        hm = grey(hs, hkw)
        ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", "ltegreyhm.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test count(hm) == length(ref) == 70
        @test hm.dm ≈ col(2) rtol = 1e-9
        @test hm.temp ≈ col(3) rtol = 1e-12
        @test hm.elec ≈ col(4) rtol = 1e-9
        @test hm.dens ≈ col(5) rtol = 1e-9
        nohm = grey(hs, hkw; hminus = false)
        @test maximum(abs.(nohm.dm ./ hm.dm .- 1)) > 1e-3                 # the H⁻ opacity matters, a little at 9300 K to 20000 K
    end
    @testset "cool atmosphere" begin
        # TEFF = 7000 K: the surface is at 5700 K, with H⁻, H₂⁺ and the hydrogen molecule; both models against TLUSTY 208
        @test absorb(MolecularIon(), 1e15, 5700.0, 1e17, 1e12) > 0 && absorb(MolecularIon(), 1e15, 10000.0, 1e17, 1e12) == 0 && absorb(MolecularIon(), 4e15, 5700.0, 1e17, 1e12) == 0
        # TLUSTY cuts H₂⁺ off above 9000 K, where Corrected() fades it out
        @test StellarAtmospheres.fade(Tlusty208(), 9000.0) == 1 && StellarAtmospheres.fade(Tlusty302(), nextfloat(9000.0)) == 0
        behaviour(Corrected()) do
            κ(T) = absorb(MolecularIon(), 1e15, T, 1e17, 1e12)
            @test κ(nextfloat(9000.0)) ≈ κ(9000.0) > 0 && κ(9100.0) == 0
            @test StellarAtmospheres.fade(Corrected(), 9050.0) == 0.5
        end
        for (name, reference) in (("hhe7lt", "ltegrey7"), ("hhe7conv", "ltegrey7conv"))
            cs, ckw = read(joinpath(REF, "hhe", name * ".5"), Spec)
            cm = grey(cs, ckw)
            ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", reference * ".txt")) if !startswith(l, "#")]
            col(k) = [r[k] for r in ref]
            @test count(cm) == length(ref) == 70
            @test cm.dm ≈ col(2) rtol = 1e-9
            @test cm.temp ≈ col(3) rtol = 1e-9
            @test cm.elec ≈ col(4) rtol = 1e-9
            @test cm.dens ≈ col(5) rtol = 1e-9
            @test minimum(cm.temp) < 6000
        end
    end
    @testset "unsupported cases" begin
        @test_throws ArgumentError solve(spec, a, abund, f; depthmode = :columnmass)
        @test_throws ArgumentError solve(spec, a, abund, f; depthmode = :limits)  # needs the depth record
        @test_throws ArgumentError solve(spec, a, abund, f; table = :hybrid)
        @test_throws ArgumentError solve(spec, a, abund, f; Trad = 2e4)
    end
end

@testset "Accretion disk" begin
    spec, kw = read(joinpath(REF, "disk", "d1lt.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    f = sample(spec, a; kw...)
    m = solve(spec, a, abund, f; kw...)
    d = accrete(spec.object; kw...)
    table(name) = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "disk", name)) if !startswith(l, "#")]
    @testset "quantities of the annulus against TLUSTY" begin
        @test d.teff ≈ 3.516528642075163e4 rtol = 1e-9
        @test d.gravity ≈ 3.93412e-2 rtol = 1e-12
        @test d.mass ≈ 59.79433720303768 rtol = 1e-9
        @test d.dissipation ≈ 1.153741493852286e11 rtol = 1e-9
        @test d.wbar ≈ 9.79374137657369e14 rtol = 1e-12
        @test d.shear ≈ 0.2975192430751329 rtol = 1e-12
        @test d.Re ≈ 2.346307338313885e4 rtol = 1e-9
        @test (d.fractv, d.dmvisc) == (0.99, 0.01)
        @test emit(spec.object) == d.teff && weigh(spec.object) == d.gravity
        @test emit(Star(35000.0, 4.0)) == 35000.0
    end
    @testset "quantities of the annulus" begin
        # the masses and radius may be given in cgs units
        K = constants()
        cgs = Disk(0.8 * K.MSUN, 1e-9 * K.MDOT_SUN, 0.01 * K.RSUN, 2.0)
        @test emit(cgs) ≈ d.teff rtol = 1e-12
        @test accrete(cgs; kw...).mass ≈ d.mass rtol = 1e-6
        # with mstar = 0 the other fields are Teff, Q and the column mass
        direct = accrete(Disk(0.0, 35000.0, 0.04, 60.0))
        @test (direct.teff, direct.gravity, direct.mass) == (35000.0, 0.04, 60.0)
        # fractv and dmvisc follow from each other
        @test accrete(spec.object; fractv = d.fractv, dmvisc = -1.0).dmvisc ≈ d.dmvisc
        @test_throws ArgumentError accrete(Disk(-1e8, 1.0, 0.9, 10.0))
        @test_throws ArgumentError accrete(spec.object; αvisc = 0.0)
    end
    @testset "frequency grid against TLUSTY" begin
        ref = table("frequencies.txt")
        order = sortperm(f.ν; rev = true)
        @test length(f) == length(ref) == 128
        @test f.ν[order] ≈ first.(ref) rtol = 1e-9
        @test f.w[order] ≈ last.(ref) rtol = 1e-9
    end
    @testset "LTE-grey model against TLUSTY" begin
        ref = table("ltegrey.txt")
        col(k) = [r[k] for r in ref]
        @test count(m) == length(ref) == 70
        @test isdisk(m)
        for (value, k) in ((m.dm, 2), (m.temp, 3), (m.elec, 4), (m.dens, 5))
            @test value ≈ col(k) rtol = 1e-9
        end
        @test m.zd ≈ col(6) rtol = 1e-9
        @test m.zd[end] == 0 && issorted(m.zd; rev = true) && issorted(m.dm)
        @test size(m.popul) == (length(a.levels), 70)
    end
    @testset "keywords" begin
        declared(g, types...) = [k for h in methods(g, types) for k in Base.kwarg_decl(h) if haskey(StellarAtmospheres.KEYWORD_DEFAULTS, k)]
        names = unique(vcat(declared(solve, typeof(spec), typeof(a), typeof(abund), typeof(f)), declared(accrete, Disk)))
        @test length(names) > 30
        defaults = (; (k => StellarAtmospheres.KEYWORD_DEFAULTS[k] for k in names)...)
        plain = solve(spec, a, abund, f)
        @test solve(spec, a, abund, f; defaults...).temp == plain.temp
        @test solve(spec, a, abund, f; kw..., αvisc = 0.1).dm[end] > m.dm[end]       # less viscosity, more mass
        @test count(solve(spec, a, abund, f; kw..., nd = 40)) == 40
        isothermal = behaviour(() -> solve(spec, a, abund, f; kw..., Tdisk = 3e4), Corrected())
        @test all(==(3e4), isothermal.temp)
    end
    @testset "radiation field" begin
        r = solve(Feautrier(), spec, a, m, f; kw...)
        @test all(iszero, r.q₀)                              # nothing above the first point
        # the emergent flux is the energy that viscosity releases below
        @test sum(f.w .* r.H) ≈ constants().SIG4P * d.teff^4 rtol = 5e-3
        # an isothermal slab without scattering that is thick at the central plane: J = B there, to second order
        dm = 10.0 .^ range(-3, 3; length = 61)
        ν, T = 1e15, 2e4
        B = StellarAtmospheres.planck(ν, T)
        χ = fill(1.0, 61)
        slab = solve(Feautrier(), Angles(3), ν, dm, fill(T, 61), fill(1.0, 61), χ, B .* χ, zeros(61);
                     boundary = StellarAtmospheres.Midplane())
        @test slab.J[end] ≈ B rtol = 1e-10
        @test slab.J[1] < 0.6B
        @test slab.H > 0
    end
    @testset "linearized equations against TLUSTY" begin
        lines = [split(l) for l in readlines(joinpath(REF, "disk", "linearization.txt")) if !startswith(l, "#")]
        theirs(tag) = (x for x in lines if x[1] == tag)
        l = linearize(Feautrier(), spec, a, abund, m, f; kw...)
        nv, nd, nf = 18, 70, length(l.equilibrium.points)
        @test size(l.rhs) == (nv, nd) && nf == 9
        # TLUSTY has the height before the populations, the package after them
        order = vcat(1:nf+3, nv, nf+4:nv-1)
        @test l.ψ[end, :] ≈ [parse(Float64, x[3]) for x in theirs("Z")] rtol = 1e-9
        blocks = Dict(tag => zeros(nv, nv, nd) for tag in ("A", "B", "C"))
        for (tag, block) in blocks, x in theirs(tag)
            i, j, id = parse.(Int, x[2:4])
            block[order[i], order[j], id] = parse(Float64, x[5])
        end
        rhs = zeros(nv, nd)
        for x in theirs("V")
            i, id = parse.(Int, x[2:3])
            rhs[order[i], id] = parse(Float64, x[4])
        end
        depths = (1, 2, 35, 69, 70)
        # an element agrees, or what it adds to its equation is nothing next to the largest term of that equation
        wrong = Tuple{String,Int,Int,Int}[]
        for id in depths, i in 1:nv
            columns = (("A", l.matrix.A, max(id - 1, 1)), ("B", l.matrix.B, id), ("C", l.matrix.C, min(id + 1, nd)))
            present(tag) = !(tag == "A" && id == 1 || tag == "C" && id == nd)
            largest = maximum(abs(blocks[tag][i, j, id] * l.ψ[j, at]) for (tag, _, at) in columns, j in 1:nv)
            for (tag, mine, at) in columns, j in 1:nv
                present(tag) || continue
                x, y = mine[i, j, id], blocks[tag][i, j, id]
                isapprox(x, y; rtol = 1e-6) || abs((x - y) * l.ψ[j, at]) <= 1e-8 * largest ||
                    push!(wrong, (tag, id, i, j))
            end
            x, y = l.rhs[i, id], rhs[i, id]
            isapprox(x, y; rtol = 1e-6) || abs(x - y) <= 1e-6 * largest || push!(wrong, ("V", id, i, 0))
        end
        @test isempty(wrong)

        c = solve(l)
        change, ψ = zeros(nv, nd), zeros(nv, nd)
        for x in theirs("X")
            i, id = parse.(Int, x[2:3])
            change[order[i], id], ψ[order[i], id] = parse(Float64, x[4]), parse(Float64, x[5])
        end
        @test c.ψ ≈ ψ rtol = 1e-8
        @test maximum(abs, c.change) ≈ maximum(abs, change) rtol = 1e-8

        # the terms that TLUSTY leaves out: the densities in the height equation, and in the first iteration the height
        # at the surface. Later iterations have the latter
        N, ne, zrow = nf + 1, nf + 3, nv
        @test all(iszero, l.matrix.B[zrow, [N, ne], 1]) && l.matrix.B[N, zrow, 1] == 0
        later = linearize(Feautrier(), spec, a, abund, m, f; kw..., iteration = 2)
        @test later.matrix.B[N, zrow, 1] < 0
        full = behaviour(() -> linearize(Feautrier(), spec, a, abund, m, f; kw...), Corrected())
        @test all(!iszero, full.matrix.B[zrow, [N, ne], 1]) && full.matrix.B[N, zrow, 1] < 0
        @test full.matrix.C[zrow, zrow, 1] == -1 && all(iszero, full.matrix.B[zrow, 1:nf, 1])
        # nothing lies below the central plane
        @test all(iszero, full.matrix.C[:, :, nd])
    end
    @testset "heights" begin
        # after `zsymmetry` iterations the heights are the integral of dm / ρ from the central plane
        l = linearize(Feautrier(), spec, a, abund, m, f; kw..., iteration = 10)
        z = l.ψ[end, :]
        @test z[end] == 0
        @test -diff(z) ≈ diff(m.dm) ./ 2 .* (1 ./ m.dens[1:end-1] .+ 1 ./ m.dens[2:end])
        @test all(abs.(l.rhs[end, :]) .<= 1e-12 * z[1])
        # the first iterations take them from the pressure gradient, which the grey model satisfies
        early = linearize(Feautrier(), spec, a, abund, m, f; kw...).ψ[end, :]
        @test early ≈ m.zd rtol = 0.05
        @test maximum(abs, linearize(Feautrier(), spec, a, abund, m, f; kw..., zsymmetry = 0).ψ[end, :] .- z) == 0
        @test_throws ArgumentError linearize(Feautrier(), spec, a, abund, m, f; kw..., hydrocorr = true)
        @test StellarAtmospheres.divert(Corrected(), [40, 30, 20]) == 40
        @test StellarAtmospheres.divert(Tlusty208(), [40, 30, 20]) == 31
        @test StellarAtmospheres.divert(Tlusty208(), [40]) == 1
        @test StellarAtmospheres.divert(Corrected(), Int[]) == StellarAtmospheres.divert(Tlusty208(), Int[]) == 0
    end
    @testset "corrected behaviour" begin
        @test StellarAtmospheres.foresee(Tlusty208(), spec.object) == 0
        @test StellarAtmospheres.foresee(Corrected(), spec.object) == d.teff
        options = (; bergfc = 1.0, ifmoff = false, hminus = true, heminus = true, rayleighH = true, rayleighHe = true, h2plus = true)
        @test StellarAtmospheres.choose(spec; options...).ioph2p === true
        @test behaviour(() -> StellarAtmospheres.choose(spec; options...).ioph2p, Corrected()) == 0
        m2 = constants(Constants()) do
            behaviour(() -> solve(spec, a, abund, f; kw...), Corrected())
        end
        @test m2.temp ≈ m.temp rtol = 2e-3
        @test m2.dm ≈ m.dm rtol = 2e-3
    end
    @testset "unsupported cases" begin
        for bad in ((; hmix = 1.0), (; depthmode = :depths), (; dmfix = :surface), (; dm1 = -1.0), (; table = :hybrid), (; Trad = 2e4),
                    (; nnewd = 1), (; nconv = -1))
            @test_throws ArgumentError solve(spec, a, abund, f; kw..., bad...)
        end
        @test_throws ArgumentError solve(Feautrier(), spec, a, m, f; kw..., zsymmetry = -1)
    end
end

@testset "Iterations of a disk" begin
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "disk", "d1nl.5"), Spec)
    theirs(path...) = read(joinpath(REF, path...), Model; disk = true)
    lt, nc, nl = theirs("disk", "d1lt.7"), theirs("disk", "d1nc.7"), theirs("models", "d1nl.7")
    # TLUSTY rounds its restart files to seven digits, and the runs with departures start from them
    agrees(m, t) = all(all(isapprox.(getfield(m, f), getfield(t, f); rtol = 1e-5)) for f in (:dm, :temp, :elec, :dens)) &&
                   all(isapprox.(m.zd, t.zd; rtol = 2e-5)) && all(isapprox.(m.popul, t.popul; rtol = 2e-4, atol = 1e-10))

    # the three runs of TLUSTY, from the specification alone
    c = converge(Feautrier(), spec; dir = REF, kw...)
    @testset "the chain against TLUSTY" begin
        @test c.converged && c.start.converged && c.start.start.converged && c.start.start.start === nothing
        @test length.((c.start.start.history, c.start.history, c.history)) == (9, 9, 13)
        # the largest relative changes of all variables in TLUSTY's logs, to three digits; its restart files are rounded
        for (stage, changes) in
            ((c.start.start, [0.303, 0.0867, 0.0121, 0.0115, 0.0122, 0.0114, 0.00327, 0.00374, 0.000103]),
             (c.start, [0.759, 0.0957, 0.0601, 0.0437, 0.0268, 0.0191, 0.00609, 0.00363, 0.000453]),
             (c, [2.08, 1.16, 0.18, 0.05, 0.018, 0.0151, 0.0127, 0.00476, 0.00436, 0.00285, 0.00513, 0.00318, 0.000748]))
            @test all(isapprox.([h.change for h in stage.history], changes; rtol = 2e-2))
        end
        @test agrees(c.start.start.model, lt)
        @test agrees(c.start.model, nc)
        @test agrees(c.model, nl)
    end

    @testset "radiative force of lines" begin
        @test S.fraction(0, 1) ≈ 0.1 rtol = 1e-7
        @test S.fraction(0, 70) ≈ 0.99 rtol = 1e-7
        @test S.fraction(-1, 7) ≈ 0.65 rtol = 1e-7
        @test S.fraction(-2, 20) ≈ 0.99 rtol = 1e-7
        @test S.fraction(0.5, 3) == 0.5
        @test_throws ArgumentError S.fraction(-0.5, 1)
        @test S.oppose(Corrected(), spec.object, nl, 3.0) == weigh(spec.object) .* nl.zd
        @test S.oppose(Tlusty208(), spec.object, nl, 3.0) == fill(3.0, length(nl.dm))
        @test S.oppose(Tlusty208(), Star(35000.0, 4.0), nl, 3.0) == fill(weigh(Star(35000.0, 4.0)), length(nl.dm))

        a = assemble(spec; dir = REF, kw...)
        abund = compose(spec; dir = REF, kw...)
        freq = sample(spec, a; kw...)
        selected, profiles = select(Feautrier(), spec, a, nc, freq, tabulate(spec, a, abund, nc, freq; kw...); kw...)
        counted(; more...) = S.integrate(Feautrier(), spec, a, abund, nl, selected; kw..., profiles, more...).counted
        online = [profiles.start[ij+1] > profiles.start[ij] for ij in 1:length(selected.ν)]
        # without gravity every point of a line is left out, above the two deepest depths
        none = counted(gravity = 0.0)
        @test all(none[.!online, :]) && all(none[:, end-1:end])
        @test count(!, none) > 0
        @test all(counted(xgrad = 1e30, gravity = 1.0))
        # with a given fraction the points left out at the surface are left out at every depth
        fixed = counted(xgrad = 1e-30, gravity = 1.0)
        @test !all(fixed[:, 1]) && all(==(fixed[:, 1]), eachcol(fixed))
    end

    @testset "corrected behaviour" begin
        @test S.exclude(Corrected(), 2.0, 1.0, false) == S.exclude(Tlusty208(), 2.0, 1.0, true) == 2.0
        @test S.exclude(Tlusty208(), 2.0, 1.0, false) == 1.0
        own = behaviour(() -> converge(Feautrier(), spec; dir = REF, kw...), Corrected())
        @test own.converged && own.start.converged && own.start.start.converged
        @test own.start.model.temp[end] ≈ nc.temp[end] rtol = 1e-3
        # the He II resonance lines, above the largest line frequency of TLUSTY's disks, heat the midplane
        @test own.model.temp[end] > 1.005 * nl.temp[end]
    end
end

# where TLUSTY departs from its intention the code does either; the tests above reproduce TLUSTY
@testset "Radiative transfer" begin
    @testset "angle points" begin
        a = Angles()
        @test a.μ ≈ [0.5 - sqrt(0.15), 0.5, 0.5 + sqrt(0.15)] rtol = 1e-13
        @test a.w ≈ [5, 8, 5] / 18 rtol = 1e-13
        for n in (1, 2, 5, 8)            # Gauss-Legendre points integrate polynomials up to degree 2n - 1 exactly
            a = Angles(n)
            @test length(a) == n && issorted(a.μ)
            @test all(sum(a.w .* a.μ .^ k) ≈ 1 / (k + 1) for k in 0:2n-1)
        end
        @test_throws ArgumentError Angles(0)
    end
    @testset "isothermal atmosphere" begin
        nd, ν, T = 80, 1e15, 1e4
        m, temp, ρ = exp10.(range(-6, 2, nd)), fill(T, nd), ones(nd)     # with χ = 1 the optical depth is m
        B = StellarAtmospheres.planck(ν, T)
        r = solve(Feautrier(), Angles(), ν, m, temp, ρ, ones(nd), fill(B, nd), zeros(nd))
        @test r.J[end] ≈ B rtol = 1e-6                                   # thermal at depth
        @test r.fK[end] ≈ 1 / 3 rtol = 1e-6                              # and isotropic
        @test 0.4B < r.J[1] < 0.6B && 0.4 < r.fH < 0.6 && r.H > 0         # half a sky at the surface
        @test all(diff(r.J) .> -1e-12B) && all(0 .< r.Λ .<= 1)              # grows inwards, to rounding
        scattering = solve(Feautrier(), Angles(), ν, m, temp, ρ, ones(nd), fill(B / 10, nd), fill(0.9, nd))
        @test scattering.J[1] < r.J[1]
        @test scattering.J[end] ≈ B rtol = 1e-6
        @test_throws DimensionMismatch solve(Feautrier(), Angles(), ν, m, temp, ρ, ones(nd - 1), fill(B, nd), zeros(nd))
    end
    @testset "flux from above the first point" begin
        # u₀ is the change of q₀ with the optical depth above the first point, χ₁ m₁ / 2ρ₁
        nd = 20
        m, temp, ρ = exp10.(range(-1, 2, nd)), fill(1e4, nd), ones(nd)
        field(χ₁) = solve(Feautrier(), Angles(), 1e15, m, temp, ρ, [χ₁; ones(nd - 1)], ones(nd), zeros(nd))
        δ = 1e-5
        @test field(1.0).u₀ ≈ (field(1 + δ).q₀ - field(1 - δ).q₀) / (2δ * m[1] / 2) rtol = 1e-6
    end
    @testset "against TLUSTY" begin
        lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "transfer.txt")))
        rows(tag) = [parse.(Float64, split(l)[2:end]) for l in lines if startswith(l, tag * " ")]
        M, F, D = rows("M"), rows("F"), rows("D")
        nd = length(M)
        m, temp, ρ = [r[2] for r in M], [r[3] for r in M], [r[4] for r in M]
        @test (nd, length(F), length(D)) == (70, 7, 7 * 70)
        # the Feautrier system is ill conditioned at small optical depths: TLUSTY's own values are good to about 5e-9
        close(x, y) = isapprox(x, y; rtol = 1e-7)
        matches(J, fK, Λ, fH, H, k) = (d = D[(k-1)*nd .+ (1:nd)];
            all(close.(J, getindex.(d, 5))) && all(close.(fK, getindex.(d, 6))) && all(close.(Λ, getindex.(d, 7))) &&
            close(fH, F[k][3]) && close(H, F[k][5]))
        for (k, f) in enumerate(F)                       # the solver, on the opacities that TLUSTY printed
            d = D[(k-1)*nd .+ (1:nd)]
            r = solve(Feautrier(), Angles(), f[2], m, temp, ρ, getindex.(d, 2), getindex.(d, 3), getindex.(d, 4))
            @test matches(r.J, r.fK, r.Λ, r.fH, r.H, k)
            @test close(r.fHlower, f[4])
        end
        spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)        # and from the start of the run
        a = assemble(spec; dir = REF, kw...)
        freq = sample(spec, a; kw...)
        model = solve(spec, a, compose(spec; dir = REF, kw...), freq; kw...)
        r = solve(Feautrier(), spec, a, model, freq; kw...)
        @test size(r.J) == size(r.fK) == size(r.Λ) == (length(freq), nd) && length(r.H) == length(freq)
        for (k, f) in enumerate(F)
            ij = Int(f[1])
            @test freq.ν[ij] == f[2]
            @test matches(r.J[ij, :], r.fK[ij, :], r.Λ[ij, :], r.fH[ij], r.H[ij], k)
        end
        for bad in ((; scheme = :dfe), (; lowerbc = :approximate), (; λcorrection = :thermal), (; ali = :tridiagonal), (; Trad = 1e4))
            @test_throws ArgumentError solve(Feautrier(), spec, a, model, freq; bad...)
        end
    end
end

@testset "Weights around a dropped line" begin
    # nine points in decreasing frequency, the last a line's: it lies between the second and third continuum points
    ν = [9.0, 8.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 7.0]
    order = [1, 2, 9, 3, 4, 5, 6, 7, 8]
    wch = zeros(9)
    kept = [trues(8); false]
    weights(b) = behaviour(() -> StellarAtmospheres.reweigh!(zeros(9), ν, wch, order, 8, kept), b)
    stopped, carried = weights(Corrected()), weights(Tlusty208())
    @test stopped[9] == carried[9] == 0
    @test stopped ≈ [1 / 2, 3 / 2, 3 / 2, 5 / 6, 4 / 3, 2 / 3, 4 / 3, 1 / 3, 0] rtol = 1e-6
    @test carried ≈ [1 / 4, 2, 8 / 3, 1 / 36, 16 / 9, 2 / 9, 16 / 9, 1 / 9, 0] rtol = 1e-6     # on through the dropped point
end

@testset "Frequency sums" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "equilibrium.txt")))
    rows(tag) = [parse.(Float64, split(l)[2:end]) for l in lines if startswith(l, tag * " ")]
    M = rows("M")
    nd = length(M)
    m, temp, ρ, ne = (getindex.(M, k) for k in 2:5)
    pop = reduce(hcat, [populate(a, abund, id, ne[id], temp[id], ρ[id] / abund.wmm[id]) for id in 1:nd])
    model = Model{Float64}(m, temp, ne, ρ, ρ ./ abund.wmm[1:nd] .+ ne, zeros(nd), pop)

    @testset "linearized levels and frequencies" begin
        @test linearize(a) == [1, 10, 11, 25, 39]
        @test linearize(a, freq) == [19, 20, 21, 32, 33, 34, 35, 36, 37]
    end
    @testset "level relations" begin
        rows_of(id) = relate(a, linearize(a), temp[id], ne[id], pop[:, id])
        R = rows_of(1)                                                   # H II and He III are the references
        @test size(R) == (7, 2 + length(a.levels))
        @test R[1, 1] == R[2, 2] == R[3, 3] == R[4, 12] == 1             # T, ne, H I n=1, H II
        @test R[4, 4] ≈ pop[2, 1] / pop[10, 1]                           # H I n=2 follows the protons
        @test R[2, 4] ≈ pop[2, 1] / ne[1]                                # one ionization below them
        @test R[2, 2+12] ≈ 2 * pop[12, 1] / ne[1]                        # He I is two ionizations below He III
        R = rows_of(40)                                                  # further in, He II is the most populated ion
        @test R[6, 2+12] ≈ pop[12, 40] / pop[25, 40]                     # so He I follows it
        @test R[2, 2+12] ≈ pop[12, 40] / ne[40]
    end
    @testset "derivatives against finite differences" begin
        id, T, n = 40, temp[40], ne[40]
        table = tabulate(a, freq.ν)
        wop, wn = weigh(a, n, T)                                        # held fixed, as the derivatives have them
        sbf, _, g = StellarAtmospheres.balance(a, n, T, wn)
        c, grad = differentiate(a, table, T, n, pop[:, id], wop, wn, g, sbf; irsct = false)
        plain = absorb(a, table, T, n, pop[:, id], wop, wn, g, sbf; irsct = false)
        χ(c, n) = c.abso .+ c.scat .- n * constants().THOMSON
        @test c.emis == plain.emis
        @test size(grad.χ) == size(grad.η) == (7, length(freq))
        # a ground level that is a variable of its own: He II, with the populations of all others fixed
        h = 1e-6 * pop[25, id]
        up, down = copy(pop[:, id]), copy(pop[:, id])
        up[25] += h
        down[25] -= h
        hi = absorb(a, table, T, n, up, wop, wn, g, sbf; irsct = false)
        lo = absorb(a, table, T, n, down, wop, wn, g, sbf; irsct = false)
        ij = argmax(abs.(grad.χ[6, :] .* pop[25, id] ./ χ(plain, n)))
        @test grad.χ[6, ij] ≈ (χ(hi, n)[ij] - χ(lo, n)[ij]) / 2h rtol = 1e-6
    end
    @testset "against TLUSTY" begin
        close(x, y) = isapprox(x, y; rtol = 1e-6)
        F, D = rows("F"), rows("D")
        table = tabulate(a, freq.ν)
        for (k, f) in enumerate(F), (l, d) in enumerate(D[3k-2:3k])
            id, ij = Int(d[1]), Int(f[1])
            wop, wn = weigh(a, ne[id], temp[id])
            sbf, _, g = StellarAtmospheres.balance(a, ne[id], temp[id], wn)
            _, grad = differentiate(a, table, temp[id], ne[id], pop[:, id], wop, wn, g, sbf;
                                    irsche = true, iophmi = true, iophem = true)
            @test all(close.(grad.χ[:, ij], d[2:8])) && all(close.(grad.η[:, ij], d[9:15]))
        end

        # from TLUSTY's model and from the model of the start of the run
        for start in (model, solve(spec, a, abund, freq; kw...))
            e = integrate(Feautrier(), spec, a, abund, start, freq; kw...)
            @test e.levels == [1, 10, 11, 25, 39] && length(e.points) == 9
            column(x, id) = x[:, id]
            compare(tag, pick) = all(rows(tag)) do r
                id = Int(r[1])
                all(close.(pick(id), r[2:end]))
            end
            @test compare("S", id -> [e.integral.value[id]; e.differential.value[id]; column(e.integral.B, id)])
            @test compare("R", id -> column(e.differential.B, id))
            @test compare("Q", id -> column(e.differential.A, id))
            @test compare("X", id -> column(e.density, id))
            @test compare("H", id -> [e.hydrostatic.value[id]; column(e.hydrostatic.B, id)])
            @test compare("G", id -> column(e.hydrostatic.A, id))
            @test compare("E", id -> [e.reint[id], e.redif[id], e.τ[id]])
        end

        for bad in ((; scheme = :dfe), (; ndre = true), (; refmode = :second), (; lowerboundary = 0), (; radiationpressure = false))
            @test_throws ArgumentError integrate(Feautrier(), spec, a, abund, model, freq; bad...)
        end
    end
    @testset "electron scattering" begin
        @test StellarAtmospheres.scatter(Corrected(), 1e16) == constants().THOMSON
        @test StellarAtmospheres.scatter(Tlusty208(), 1e16) < constants().THOMSON
        e = behaviour(Corrected()) do
            integrate(Feautrier(), spec, a, abund, model, freq; kw...)
        end
        t = integrate(Feautrier(), spec, a, abund, model, freq; kw...)
        @test e.τ ≈ t.τ rtol = 1e-3
        @test e.integral.value != t.integral.value
    end
end

@testset "Linearized equations" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    read_lines(file) = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", file)))
    M = [parse.(Float64, split(l)[2:end]) for l in read_lines("equilibrium.txt") if startswith(l, "M ")]
    nd = length(M)
    m, temp, ρ, ne = (getindex.(M, k) for k in 2:5)
    pop = reduce(hcat, [populate(a, abund, id, ne[id], temp[id], ρ[id] / abund.wmm[id]) for id in 1:nd])
    model = Model{Float64}(m, temp, ne, ρ, ρ ./ abund.wmm[1:nd] .+ ne, zeros(nd), pop)
    lines = split.(read_lines("linearization.txt"))
    # the lines of the back substitution come from the bottom up
    columns(tag) = reduce(hcat, [parse.(Float64, l[3:end]) for l in reverse(lines) if l[1] == tag])

    # the largest difference from TLUSTY's blocks, each column multiplied by the value of its variable and each
    # difference divided by the largest such element of the row
    function deviation(l, case)
        worst = 0.0
        for (tag, mine) in (("A", l.matrix.A), ("B", l.matrix.B), ("C", l.matrix.C))
            theirs = Dict{NTuple{3,Int},Float64}()
            for r in lines
                r[1] == tag && r[2] == case || continue
                theirs[Tuple(parse.(Int, r[3:5]))] = parse(Float64, r[6])
            end
            for (d, i) in unique((k[1], k[2]) for k in keys(theirs))
                ψ = l.ψ[:, d + (tag == "C") - (tag == "A")]
                scale = maximum(abs(get(theirs, (d, i, j), 0.0) * ψ[j]) for j in axes(mine, 2))
                for j in axes(mine, 2)
                    worst = max(worst, abs(mine[i, j, d] - get(theirs, (d, i, j), 0.0)) * abs(ψ[j]) / scale)
                end
            end
        end
        worst
    end

    l = linearize(Feautrier(), spec, a, abund, model, freq; kw...)
    @testset "against TLUSTY" begin
        @test size(l.rhs) == (17, nd)
        @test deviation(l, "1") < 1e-8
        other = linearize(Feautrier(), spec, a, abund, model, freq; kw..., τdiv = 1e-30, lowerbc = :firstorder, radzero = 1e-3)
        @test deviation(other, "2") < 1e-8

        # the system is ill conditioned at small optical depths, where the two sets of blocks, which differ by 1e-9,
        # have solutions that differ by 1e-5 of the variables
        c = solve(l)
        @test maximum(abs.(c.δ .- columns("X")) ./ abs.(l.ψ)) < 3e-5
        @test all(isapprox.(c.ψ, columns("Z"); rtol = 3e-5))
        @test c.change == c.δ ./ l.ψ

        # from the model of the start of the run
        start = linearize(Feautrier(), spec, a, abund, solve(spec, a, abund, freq; kw...), freq; kw...)
        @test deviation(start, "1") < 1e-5

        # microturbulence adds the pressure ρ ξ² / 2 to the hydrostatic equilibrium, row 10; no line here feels it
        stirred = linearize(Feautrier(), spec, a, abund, model, freq; kw..., ξ = 5.0)
        turb, ρ = 5e5^2 / 2, model.dens
        @test stirred.rhs[10, 1] - l.rhs[10, 1] ≈ -turb * ρ[1] / m[1] rtol = 1e-6
        @test stirred.rhs[10, 2:end] .- l.rhs[10, 2:end] ≈ -turb .* diff(ρ) rtol = 1e-6
        still = linearize(Feautrier(), spec, a, abund, model, freq; kw..., ξ = 5.0, turbpressure = false)
        @test still.matrix.B == l.matrix.B && still.rhs == l.rhs
    end
    @testset "limits of the changes" begin
        c, tight = solve(l), solve(l; limittemp = 1.01, limitdensity = 1.02, limitglobal = 1.5)
        @test tight.δ == c.δ
        ratio = tight.ψ ./ l.ψ
        within(r, f) = all(1 / f - 1e-12 .<= r .<= f + 1e-12)
        @test within(ratio[11, :], 1.01) && within(ratio[[10, 12], :], 1.02) && within(ratio, 1.5)
        @test solve(l; overrelax = 0.0).ψ[13:17, :] == l.ψ[13:17, :]
    end
    @testset "solution of the blocks" begin
        blocks = BlockTridiagonal([Float64((i + 2j + 3d) % 7) for i in 1:3, j in 1:3, d in 1:5],
                                  [Float64((i + j + d) % 5) + 20 * (i == j) for i in 1:3, j in 1:3, d in 1:5],
                                  [Float64((2i + j + d) % 3) for i in 1:3, j in 1:3, d in 1:5])
        x = [Float64(i - d) for i in 1:3, d in 1:5]
        @test blocks \ (blocks * x) ≈ x
        @test_throws DimensionMismatch blocks \ zeros(3, 4)
        @test_throws DimensionMismatch BlockTridiagonal(zeros(2, 2, 3), zeros(2, 2, 3), zeros(2, 2, 4))
    end
    @testset "density term at the surface" begin
        corrected = behaviour(Corrected()) do
            linearize(Feautrier(), spec, a, abund, model, freq; kw...)
        end
        total = constants().BOLTZMANN * temp[1] / m[1]
        @test l.matrix.B[10, 10, 1] == total                        # TLUSTY leaves the term out
        @test corrected.matrix.B[10, 10, 1] < total
    end
end

@testset "Negligible groups in LTE" begin
    # TLUSTY leaves level groups below `popzch` of their element out of the convergence test (PRCHAN), in LTE too; the
    # made-up Mg of the collision rates with the limit raised, so that groups of this small case fall below it
    spec, kw = read(joinpath(REF, "metals", "toylt.5"), Spec)
    theirs = read(joinpath(REF, "metals", "toylt.7"), Model)
    c = converge(Feautrier(), spec; dir = REF, kw...)
    changes = [2.92, 0.937, 0.483, 0.204, 0.103, 0.0647, 0.0306, 0.0126, 0.00516, 0.00203, 0.000304]
    temperature = [0.118, 0.0354, 0.0189, 0.00816, 0.00343, 0.00202, 0.00124, 0.000478, 0.000184, 7.07e-5, 2.0e-5]
    @test c.converged && length(c.history) == length(changes)
    @test all(isapprox.([h.change for h in c.history], changes; rtol = 1e-2))
    @test all(isapprox.([h.temperature for h in c.history], temperature; rtol = 1e-2))
    for field in (:dm, :temp, :elec, :dens)
        @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
    end
end

@testset "Lines of trace levels" begin
    # The made-up Mg with its lines out of detailed balance, from the model of the LTE case above, with Ng's
    # extrapolation at the fifth iteration. Its first iterations hold levels that are left out of the rate equations but
    # still have a population; its extrapolation takes what TLUSTY keeps from the last Λ iteration.
    spec, kw = read(joinpath(REF, "metals", "toyline.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    freq = sample(spec, atoms; kw...)
    start = read(joinpath(REF, "metals", "toylt.7"), Model)
    theirs = read(joinpath(REF, "metals", "toyline.7"), Model)
    c = converge(Feautrier(), spec, atoms, abund, start, freq; kw...)
    changes = [0.607, 0.345, 0.278, 0.196, 0.16, 0.12, 0.0956, 0.0751, 0.0576, 0.0363, 0.0246, 0.0165, 0.0148, 0.0091,
               0.00565, 0.0036, 0.00332, 0.00207, 0.00125, 0.000825]
    temperature = [0.0504, 0.0113, 0.00542, 0.00248, 0.00102, 0.00111, 0.000625, 0.00036, 0.000387, 0.000454, 0.000265,
                   0.000172, 0.000134, 0.000126, 6.38e-5, 4.69e-5, 3.9e-5, 4.59e-5, 3.35e-5, 2.62e-5]
    @test c.converged && length(c.history) == length(changes)
    @test all(isapprox.([h.change for h in c.history], changes; rtol = 5e-3))
    @test all(isapprox.([h.temperature for h in c.history], temperature; rtol = 5e-3))
    for field in (:dm, :temp, :elec, :dens)
        @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
    end
end

@testset "TLUSTY 3.02" begin
    S = StellarAtmospheres
    @testset "switches" begin
        @test S.retains(Tlusty302(), :rosseland) && !S.retains(Tlusty302(), :standard)
        @test !S.retains(Tlusty208(), :rosseland) && !S.retains(Corrected(), :rosseland)
        @test S.extent(Tlusty302(), 2, 1.0, 1) == 0 && S.extent(Tlusty208(), 2, 1.0, 1) == 2.5
        @test S.carry(Tlusty302(), 3.0) == 1 && S.carry(Tlusty208(), 3.0) == 3
        @test S.reaches(Tlusty302(), S.Structure, 9.0, 1.0) && !S.reaches(Tlusty302(), S.Structure, 11.0, 1.0)
        @test S.reaches(Tlusty302(), S.Synthesis, 11.0, 1.0) && S.reaches(Tlusty208(), S.Structure, 11.0, 1.0)
        @test S.reaches(Corrected(), S.Structure, 11.0, 1.0)
        @test S.repeated(Tlusty302(), S.Structure, 0.9) == 0.9 && S.repeated(Tlusty302(), S.Synthesis, 0.9) == 1
        @test !S.completes(Tlusty302()) && S.completes(Tlusty208()) && S.completes(Corrected())
        @test S.incline(Tlusty302(), 2.0) == -1 == S.incline(Corrected(), 2.0) && S.incline(Tlusty208(), 2.0) == 2
        @test S.statistical(Tlusty302()) == 1 && S.statistical(Corrected()) == 2
        @test S.spell(Tlusty302(), 4 / 3) == Float32(4 / 3) && S.store(Tlusty302(), 4 / 3) == 4 / 3
        # 3.02 stops once no population at the surface changes by more than ten times the limit
        @test S.suffices(Tlusty302(), [5e-3, -9e-3], 1e-3) && !S.suffices(Tlusty302(), [5e-3, -2e-2], 1e-3)
        @test !S.suffices(Tlusty208(), [0.0], 1e-3) && !S.suffices(Corrected(), [0.0], 1e-3)
        # the equation of state is solved closer than TLUSTY 208 solves it
        @test S.persist(Tlusty208()) == (1e-3, 10) && S.persist(Tlusty302()) == S.persist(Corrected()) == (1e-6, 50)
        # the difference points of convection take Irwin's partition functions on both sides of 16000 K
        for (T, straddling) in ((15000.0, false), (15900.0, true), (16100.0, true), (17000.0, false))
            @test S.straddles(Tlusty302(), T, 0.01) == S.straddles(Corrected(), T, 0.01) == straddling
            @test !S.straddles(Tlusty208(), T, 0.01)
        end
    end
    # 3.02's own values at the surface of a cool star, across 16000 K, deep in a hot atmosphere and at its surface. With
    # 208's equation of state, partition functions and entropy the adiabatic gradient is up to 38% off
    @testset "convective derivatives" begin
        cases = filter(!startswith("#"), readlines(joinpath(@__DIR__, "reference302", "hhe", "derivatives.txt")))
        behaviour(Tlusty302()) do
            for case in cases
                name, numbers... = split(case)
                spec, kw = read(joinpath(REF, split(name, '/')...), Spec)
                T, pgas, prad, theirs... = parse.(Float64, numbers)
                d = differentiate(compose(spec; dir = REF, kw...), 1, T, pgas, prad)
                @test all(isapprox.((d.rho, d.heatcp, d.grdadb), Tuple(theirs); rtol = 1e-5))
            end
        end
    end
    # the neutrals dissolve the upper levels: WNSTOR's probabilities at two depths of an A star
    @testset "neutral perturbers" begin
        rows = filter(!startswith("#"), readlines(joinpath(@__DIR__, "reference302", "hhe", "occupation.txt")))
        @test length(rows) == 2
        behaviour(Tlusty302()) do
            for row in rows
                ne, T, N, w8, w12, z8 = parse.(Float64, split(row))
                w, a = occupy(ne, T; perturbers = N)
                @test [w[8], w[12], occupy(8.0, a, ne, 2.0; perturbers = N)] ≈ [w8, w12, z8] rtol = 1e-6
                @test occupy(ne, T)[1][12] - w12 > 1e-5w12     # without them
            end
        end
        survive(b, program, z) = S.survive(b, program, 10, z, 1e16)
        @test survive(Tlusty208(), S.Structure, 1) == 1
        @test survive(Corrected(), S.Structure, 1) == survive(Corrected(), S.Synthesis, 1)
        @test survive(Corrected(), S.Structure, 1) < survive(Corrected(), S.Structure, 2) < 1
        @test survive(Tlusty302(), S.Structure, 1) ≈ survive(Tlusty302(), S.Structure, 2) rtol = 1e-6
        @test survive(Tlusty302(), S.Synthesis, 1) ≈ survive(Corrected(), S.Synthesis, 1) rtol = 1e-3
        spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
        a = assemble(spec; dir = REF, kw...)
        pop = zeros(length(a.levels))
        for ion in a.ions
            ion.iz == 1 && (pop[ion.nfirst] = ion.atom)    # 1 for H I, 2 for He I
        end
        @test behaviour(() -> S.perturb(S.Structure, a, pop), Tlusty302()) == 1
        @test behaviour(() -> S.perturb(S.Synthesis, a, pop), Tlusty302()) == 3
        @test behaviour(() -> S.perturb(S.Structure, a, pop), Corrected()) == 3
    end
    # 3.02 counts the Rayleigh scattering of H I in the Rosseland mean, which 208 did not, and has none of He I in the
    # far ultraviolet. Both matter in a grey model of 15000 K
    @testset "Rayleigh scattering" begin
        ν = [7e14, 9e14]
        @test S.mute(Tlusty302(), S.Structure, ν[1], 1.0) == 1 && S.mute(Tlusty302(), S.Structure, ν[2], 1.0) == 0
        @test S.mute(Tlusty302(), S.Synthesis, ν[2], 1.0) == 1 == S.mute(Corrected(), S.Structure, ν[2], 1.0)
        for b in (Corrected(), Tlusty302(), Tlusty208())
            c = S.Continuum(ones(2), zeros(2), fill(3.0, 2))
            S.extinguish!(b, c, 0.0)
            @test c.abso == fill(b isa Tlusty208 ? 1.0 : 4.0, 2)
        end
        behaviour(Tlusty302()) do
            input = replace(read(joinpath(REF, "hhe", "hhe35lt.5"), String), "35000." => "15000.")
            spec, kw = read(IOBuffer(input), Spec; dir = joinpath(REF, "hhe"))
            a = assemble(spec; dir = REF, kw...)
            m = solve(spec, a, compose(spec; dir = REF, kw...), sample(spec, a; kw...); kw...)
            r = read(joinpath(@__DIR__, "reference302", "hhe", "cool.7"), Model)
            @test all(all(isapprox.(getfield(m, k), getfield(r, k); rtol = 5e-6)) for k in (:dm, :temp, :elec, :dens))
            @test all(isapprox.(m.popul, r.popul; rtol = 1e-5))
        end
    end
    # SYNSPEC 2.01 puts the correlation parameter of its pseudo-continua to zero, which 54 did not. In the grey model of
    # 15000 K that lowers the flux redward of the Balmer edge by up to 1%
    @testset "pseudo-continua of SYNSPEC 2.01" begin
        @test S.correlate(Tlusty302(), S.Synthesis) == 0
        @test S.correlate(Tlusty302(), S.Structure) == S.HM_A == S.correlate(Tlusty208(), S.Synthesis)
        rows = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "reference302", "hhe", "cool.cont"))]
        λ, H = first.(rows), last.(rows)
        behaviour(Tlusty302()) do
            input = replace(read(joinpath(REF, "hhe", "hhe35lt.5"), String), "35000." => "15000.")
            spec, kw = read(IOBuffer(input), Spec; dir = joinpath(REF, "hhe"))
            a = assemble(spec; dir = REF, kw...)
            m = read(joinpath(@__DIR__, "reference302", "hhe", "cool.7"), Model)
            @test all(isapprox.(synthesize(spec, a, m, λ; kw...).H, H; rtol = 2e-4))
        end
    end
    # what 3.02 and SYNSPEC 2.01 do differently in damping, collisions, convection and at the ends of tables
    @testset "rules" begin
        old, new, light = Tlusty208(), Tlusty302(), constants().LIGHT
        @test S.exponentiate(old, -2.0) ≈ 0.01 rtol = 1e-6             # with TLUSTY's ln 10
        @test S.exponentiate(new, -2.0) == -2 && S.exponentiate(old, 2.0) == 2
        ν = 1e15
        classical = S.radiate(new, 0.0, ν)
        @test S.radiate(new, -0.5, ν) == classical > 0 == S.radiate(old, -0.5, ν)
        @test S.radiate(new, -2.0, ν) == 0 && S.radiate(new, 2.0, ν) == 2 == S.radiate(old, 2.0, ν)
        width(b, s₁) = S.press(b, (s₁, 0.5, 1.0), 4.0, 1e4, 1e14)
        @test width(new, 0.0) == 0 == width(old, -1.5) && width(new, 2.0) == width(old, 2.0) == 1e14 * 201
        @test width(new, -1.5) ≈ 1.5 * width(old, 0.0) rtol = 1e-7
        spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
        ion = assemble(spec; dir = REF, kw...).ions[end]
        @test S.climb(old, ion) == ion.icup > 0 == S.climb(new, ion)
        @test S.heat(new, 1.0, 2.0, 1e-3) == 2 && S.heat(old, 1.0, 2.0, 60.0) == 0
        @test S.heat(old, 1.0, 2.0, 1e-3) ≈ 2 * (1 - exp(-1e-3))
        @test S.heat(Corrected(), 1.0, 2.0, 60.0) == 2 && S.heat(Corrected(), 1.0, 2.0, 0.0) == 0
        @test S.reveal(Corrected(), 3.0) == 3 && S.reveal(old, 3.0) == 0 == S.reveal(new, 3.0)
        λ² = (light / ν)^2
        rayleigh(c) = (5.799e-13 + (1.422e-6 + c / λ²) / λ²) / λ²^2
        @test S.scatter(new, S.OpacityTable, ν, light) ≈ rayleigh(2.78) rtol = 1e-6
        @test S.scatter(old, S.OpacityTable, ν, light) ≈ rayleigh(2.784) rtol = 1e-6
        hot() = absorb(MolecularAnion(), light / 1e4, 1e5, 1e10, 1e15)        # above the H₂⁻ table
        @test behaviour(hot, new) == 0
        @test_throws ArgumentError behaviour(hot, old)
        table = S.Induced([0.0, 1e4], [1000.0, 2000.0], [-90.0 -91.0; -90.0 -91.0])
        cold(b) = S.collide(b, table, 5e3 * S.CIA_LIGHT, 500.0, 1e19, 1e19)
        @test cold(old) == 0 == cold(Corrected())
        @test cold(new) ≈ 1e38 / S.AMAGAT^2 * exp(-89.5) rtol = 1e-12         # extrapolated
        @test S.reject(new) == -50 && S.reject(old) == -30
        @test S.tune(new, 2) == S.tune(new, 4)
        @test S.tune(new, 2) ≈ 227.9384 rtol = 1e-7
        @test S.tune(old, 2) ≈ 227.838 rtol = 1e-7
        @test S.tune(old, 4) ≈ 227.7776 rtol = 1e-7
    end
    # what 3.02 changes in the grey model and the Rybicki scheme of a convective white dwarf
    @testset "convective models" begin
        old, new = Tlusty208(), Tlusty302()
        @test S.overlays(old) && S.overlays(Corrected()) && !S.overlays(new)
        @test S.shades(new) && S.shades(Corrected()) && !S.shades(old)
        @test S.clips(old) && S.clips(Corrected()) && !S.clips(new)
        @test S.discard(old, 2.0) == 2 && S.discard(new, 2.0) == 0
        @test S.logarithmic(new) && !S.logarithmic(old) && !S.logarithmic(Corrected())
        pgas, pradt = [4.0, 9.0], [16.0, 25.0]
        @test S.compress(old, 1.0, pgas, 2, 1) == 1 && S.compress(new, 1.0, pgas, 2, 1) == 6
        @test S.beneath(old, 1.0, pradt, 1) == 1 && S.beneath(new, 1.0, pradt, 1) == 20
        @test S.deepest(old, 1.0) == 1 && S.deepest(new, 1.0) == constants().PCK
        # the derivatives of the convective flux: 3.02 fixes two slips of 208 and adds terms of its own
        @test S.attenuate(old, 0.5) == 1 && S.attenuate(new, 0.5) == 0.5 == S.attenuate(Corrected(), 0.5)
        @test S.subtract(old, 1, 2, 4) == -2 && S.subtract(new, 1, 2, 4) == 3 == S.subtract(Corrected(), 1, 2, 4)
        @test S.nudge(old, 0.01) == 0.001 == S.nudge(Corrected(), 0.01) && S.nudge(new, 0.01) == 0.01
        @test S.pin(old, 0.4) === nothing === S.pin(Corrected(), 0.4) && S.pin(new, 0.4) == 0.4
        @test S.skips(new, 0.0) && !S.skips(new, 1.0) && !S.skips(old, 0.0)
        radiative, convective = (b = 2.0, excess = 0.0), (b = 2.0, excess = 1.0)
        @test S.inherit(new, radiative, convective) === convective && S.inherit(old, radiative, convective) === radiative
        @test all(S.factors(convective, 3.0) .≈ (0.5, -1.5)) && S.factors(radiative, 3.0) == (0, 0)
        @test S.adjust(old, 1.0, 2.0, 0.01, 3.0, 0.01) == 0 && S.adjust(new, 1.0, 2.0, 0.01, 3.0, 0.01) ≈ -31
    end
    # He II 4 → 6, which SYNSPEC 2.01 puts 3 Å to the red of 54's in vacuum wavelengths. It needs the table of the
    # line: with approximate profiles alone SYNSPEC 2.01 stops with a segmentation fault
    @testset "He II lines of SYNSPEC 2.01" begin
        rows = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "reference302", "hhe", "helium.spec"))]
        spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
        model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
        list = read(joinpath(REF, "hhe", "ha.list"), LineList)
        options = (; kw..., dir = REF, ionizedhelium = true, heliumprofile = :schoening)
        function compare(b)
            behaviour(b) do
                a = assemble(spec; dir = REF, kw...)
                s = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    chosen = select(list, spec, a, model, [6550.0, 6575.0]; depth = 50, options...)
                    grid = sample(chosen, model, (6550, 6575); spacing = 0.01, depth = 50, options...)
                    synthesize(spec, a, model, grid; options...)
                end
                maximum(rows) do (λ, H)
                    i = clamp(searchsortedlast(s.λ, λ), 1, length(s.λ) - 1)
                    w = (λ - s.λ[i]) / (s.λ[i+1] - s.λ[i])
                    abs(((1 - w) * s.H[i] + w * s.H[i+1]) / H - 1)
                end
            end
        end
        @test compare(Tlusty302()) < 5e-4
        @test compare(Tlusty208()) > 0.05
    end
    # SYNSPEC 2.01 takes the spacing of the points times a single-precision 0.1: where lines are a whole number of
    # spacings apart, it sets one point fewer between them
    @testset "points of SYNSPEC 2.01" begin
        rows = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "reference302", "hhe", "points.spec"))]
        behaviour(Tlusty302()) do
            spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
            a = assemble(spec; dir = REF, kw...)
            model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
            list = read(joinpath(REF, "hhe", "hhe35nl.list"), LineList)
            s = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                chosen = select(list, spec, a, model, [1400.0, 1410.0]; depth = 50, dir = REF, kw...)
                grid = sample(chosen, model, (1400, 1410); spacing = 0.01, depth = 50, dir = REF, kw...)
                synthesize(spec, a, model, grid; dir = REF, kw...)
            end
            @test length(s.λ) == length(rows)
            @test all(isapprox.(s.λ, first.(rows); atol = 2e-4))
            @test all(isapprox.(s.H, last.(rows); rtol = 5e-3))
        end
    end
    @testset "hhe35lt" begin
        dir = joinpath(@__DIR__, "reference302", "hhe")
        close(m, r, tol) = all(isapprox.(m, r; rtol = tol))
        behaviour(Tlusty302()) do
            spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
            a = assemble(spec; dir = REF, kw...)
            freq = sample(spec, a; kw...)
            abund = compose(spec; dir = REF, kw...)
            m, r = solve(spec, a, abund, freq; kw...), read(joinpath(dir, "grey.7"), Model)
            @test all(close(getfield(m, k), getfield(r, k), 5e-6) for k in (:dm, :temp, :elec, :dens))
            @test close(m.popul, r.popul, 1e-5)
            c, r = converge(Feautrier(), spec, a, abund, freq; kw...), read(joinpath(dir, "hhe35lt.7"), Model)
            @test c.converged && length(c.history) == 9           # as 3.02 does
            @test all(close(getfield(c.model, k), getfield(r, k), 5e-4) for k in (:dm, :temp, :elec, :dens))
            @test close(c.model.popul, r.popul, 1e-2)
            @test_throws ArgumentError solve(spec, a, abund, freq; kw..., greynd = 100)
        end
    end
    # models that 3.02 computed from the inputs of ../reference, with the largest relative differences of their
    # structure and of their populations above 1e-8 of the largest at a depth
    @testset "models of the test inputs" begin
        newer(name) = read(joinpath(@__DIR__, "reference302", split(name, '/')...), Model)
        function load(name; extra...)
            spec, kw = read(joinpath(REF, split(name, '/')...), Spec)
            k = (; kw..., extra...)
            a = assemble(spec; dir = REF, k...)
            (; spec, a, abund = compose(spec; dir = REF, k...), freq = sample(spec, a; k...), k)
        end
        grey(p; kw...) = solve(p.spec, p.a, p.abund, p.freq; p.k..., kw...)
        iterate_(method, p; kw...) = converge(method, p.spec, p.a, p.abund, p.freq; p.k..., kw...).model
        iterate_(method, p, start; kw...) = converge(method, p.spec, p.a, p.abund, start, p.freq; p.k..., kw...).model
        function agree(m, name, tol, poptol)
            r = newer(name)
            for k in (:dm, :temp, :elec, :dens)
                @test all(isapprox.(getfield(m, k), getfield(r, k); rtol = tol))
            end
            isempty(r.popul) && return
            chosen = r.popul .> 1e-8 .* maximum(r.popul; dims = 1)
            @test all(isapprox.(m.popul[chosen], r.popul[chosen]; rtol = poptol))
        end
        behaviour(Tlusty302()) do
            lt = newer("hhe/hhe35lt.7")
            agree(iterate_(Feautrier(), load("hhe/hhe35nc.5"), lt), "hhe/hhe35nc.7", 3e-4, 1e-2)
            nc = newer("hhe/hhe35nc.7")
            agree(iterate_(Feautrier(), load("hhe/hhe35nl.5"), nc), "hhe/hhe35nl.7", 2e-5, 2e-4)
        # the seventh iteration is Ng's: 3.02 shares the extrapolated level groups in the ratios of the populations
        # that the Λ iteration ended with, and keeps the mean intensities of the same populations
        seventh, theirs = iterate_(Feautrier(), load("hhe/hhe35nl.5"), nc; niter = 7), newer("hhe/hhe35nlng.7")
        agree(seventh, "hhe/hhe35nlng.7", 1e-5, 6e-5)
        # every population, as the groups differ in levels with some 1e-18 of the atoms
        @test all(isapprox.(seventh.popul, theirs.popul; rtol = 6e-5))
        p, final = load("hhe/hhe35nl.5"), newer("hhe/hhe35nl.7")
        for (b, current) in ((Tlusty302(), true), (Tlusty208(), false))
            e = behaviour(b) do
                linearize(Feautrier(), p.spec, p.a, p.abund, final, p.freq; p.k..., abund = p.abund, entering = nc).equilibrium
            end
            @test (e.intensity == e.radiation.J[e.points, :]) == current
        end
            # 3.02 diverges with the differential form at the surface, whose derivatives lack the Eddington factor: the
            # row of its equation is compared as the first iteration has it
            p, surface = load("hhe/hhe35nc.5"), (; τdiv = 0.0, lowerboundary = 70)
            m = iterate_(Feautrier(), p, lt; niter = 0, surface...)
            l = linearize(Feautrier(), p.spec, p.a, p.abund, m, p.freq; p.k..., abund = p.abund, surface...)
            rows = filter(!startswith("#"), readlines(joinpath(@__DIR__, "reference302", "hhe", "surface.txt")))
            row, theirs = length(l.equilibrium.points) + 2, parse.(Float64, rows)
            @test all(isapprox.(l.matrix.B[row, :, 1], theirs[1:end-1]; rtol = 1e-5))
            @test l.rhs[row, 1] ≈ theirs[end] rtol = 1e-4
            agree(iterate_(Feautrier(), load("hhe/hhe35lt.5"); ξ = 10.0), "turb/hhe35lt.7", 5e-4, 1e-2)
            agree(grey(load("hhe/hhe115conv.5"); ξ = 8.0), "turb/conv.7", 1e-3, 2e-2)
            # seven iterations: the eighth of 3.02 swings, differently for a change of 1e-5 in the model it starts from
            turbulent = newer("turb/hhe35nc.7")
            agree(iterate_(Feautrier(), load("hhe/hhe35nl.5"; ξ = 10.0), turbulent; niter = 7), "turb/hhe35nl.7", 2e-4,
                  5e-4)

            iron = newer("iron/toyiron.7")
            agree(iterate_(Feautrier(), load("iron/toyiron.5")), "iron/toyiron.7", 3e-4, 5e-3)
            agree(iterate_(Feautrier(), load("iron/toyfe.5"), iron), "iron/toyfe.7", 3e-4, 1e-2)
            metal = newer("metals/toylt.7")
            agree(iterate_(Feautrier(), load("metals/toyline.5"), metal), "metals/toyline.7", 3e-4, 5e-3)
            agree(iterate_(Feautrier(), load("metals/toysamp.5"), metal), "metals/toysamp.7", 5e-4, 3e-2)
            # their lines with a Voigt profile that does not vary with depth (LCOMP = F, IPROF = 1), which 3.02 leaves
            # without one on the explicit grid and gives the Doppler profile on the sampled one
            fixed = mktempdir()
            cp(joinpath(REF, "data"), joinpath(fixed, "data"))
            for file in ("toyline.dat", "toyline2.dat")
                path = joinpath(fixed, "data", file)
                record = r"(-1 +)0( .*\n) +T(.*)"
                write(path, replace(read(path, String), record => s"\g<1>1\2 F\3\n 1.e12 0. 0. 0. 0."))
            end
            for (name, theirs) in (("toyline", "toyfixed"), ("toysamp", "toysampfixed"))
                lines = load("metals/$name.5"; dir = fixed)
                agree(iterate_(Feautrier(), lines, metal), "metals/$theirs.7", 3e-6, 1e-3)
                # the other behaviours give such a line its own profile on both grids
                profiles() = StellarAtmospheres.tabulate(lines.spec, lines.a, lines.abund, metal, lines.freq; lines.k...).σ
                released = profiles()
                @test iszero(released) == (name == "toyline")
                for other in (Corrected(), Tlusty208())
                    own = behaviour(profiles, other)
                    @test all(any(>(0), own; dims = 1)) && own != released
                end
            end

            # the approximate Stark profile needs a higher principal quantum number above; the toy Mg has a line
            # between levels of n = 3, for which 3.02 writes NaN
            stark = mktempdir()
            cp(joinpath(REF, "data"), joinpath(stark, "data"))
            for file in ("toyline.dat", "toyline2.dat")
                path = joinpath(stark, "data", file)
                write(path, replace(read(path, String), r"(-1 +)0( )" => s"\g<1>2\2"))
            end
            @test_throws "not n = 3 to 3" iterate_(Feautrier(), load("metals/toyline.5"; dir = stark), metal)

            agree(grey(load("molecules/cool.5")), "molecules/cool.7", 2e-4, 2e-4)
            agree(grey(load("molecules/cool.5"; hmix = 1.0)), "molecules/convective.7", 2e-3, 1e-5)
            # without molecules and without levels of helium, whose atoms 3.02 then leaves out
            agree(grey(load("molecules/warm.5")), "molecules/warm.7", 2e-4, 2e-4)

            # both converged beyond the default, at which 3.02 stops with the flux 1% off in the deepest layers
            convective = load("hhe/hhe9conv.5")
            agree(iterate_(Rybicki(), convective, grey(convective); Δmax = 1e-7, niter = 60), "hhe/hhe9convr.7", 1e-3,
                  5e-3)

            # 3.02 adds the far wings of Lyman γ to δ and above whether the atom has those levels or not, which this one
            # with three levels has not: its models are those of a copy that stops at the levels of the atom
            dwarf = load("dwarf/dwarf.5")
            agree(grey(dwarf), "dwarf/grey.7", 5e-4, 1e-3)
            agree(iterate_(Rybicki(), dwarf, newer("dwarf/grey.7")), "dwarf/dwarf.7", 5e-3, 3e-2)

            spec, kw = read(joinpath(REF, "optab", "g55l.5"), Spec)
            table = read(joinpath(REF, "optab", "table.dat"), OpacityTable)
            sections = tabulate(table, StellarAtmospheres.sample(table; nfreqtable = 500).ν)
            # 3.02 takes IFMOL from the table, so that radiative.7 has molecules although its flags switch them off; neither
            # code converges on it
            for (name, extra, tol) in (("rybicki.7", (;), 1e-3), ("radiative.7", (; hmix = -1.0), 1e-3))
                k = (; kw..., extra..., nfreqtable = 500)
                abund, atoms = compose(spec; dir = REF, k...), assemble(spec; dir = REF, k...)
                c = converge(Rybicki(), spec, atoms, abund, solve(spec, atoms, abund, sections; k...), sections; k...)
                agree(c.model, "optab/$name", tol, tol)
            end
        end
    end
end

@testset "Convergence" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    theirs = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)        # TLUSTY's converged LTE model

    c = converge(Feautrier(), spec, a, abund, freq; kw...)
    @testset "against TLUSTY" begin
        @test c.converged
        # the largest relative changes of all variables and of the temperature in TLUSTY's log, to three digits
        changes = [4.42, 1.06, 0.445, 0.207, 0.125, 0.0723, 0.0276, 0.0112, 0.00422, 0.00149, 0.000317]
        temperature = [0.115, 0.0348, 0.0168, 0.00657, 0.00262, 0.00142, 0.000781, 0.000276, 9.69e-5, 3.40e-5, 1.89e-5]
        @test length(c.history) == length(changes)
        @test [h.change for h in c.history] ≈ changes rtol = 1e-2
        @test all(isapprox.([h.temperature for h in c.history], temperature; rtol = 1e-2))
        @test findall(h -> h.reused, c.history) == [5, 6, 8, 9, 10]
        @test findall(h -> h.extrapolated, c.history) == [7, 11]
        for field in (:dm, :temp, :elec, :dens)
            @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
        end
        @test all(isapprox.(c.model.popul, theirs.popul; rtol = 5e-5))
        @test c.radiation.J == solve(Feautrier(), spec, a, c.model, freq; kw...).J
    end
    @testset "corrected behaviour" begin
        corrected = behaviour(Corrected()) do
            converge(Feautrier(), spec, a, abund, freq; kw...)
        end
        @test corrected.converged
        @test all(isapprox.(corrected.model.temp, c.model.temp; rtol = 1e-2))
    end
    @testset "settings of the iterations" begin
        start = solve(spec, a, abund, freq; kw...)
        one = converge(Feautrier(), spec, a, abund, start, freq; kw..., niter = 1)
        @test !one.converged && length(one.history) == 1
        @test one.model.temp != start.temp
        plain = converge(Feautrier(), spec, a, abund, start, freq; kw..., niter = 8, kantorovich = 0, ngstart = 0)
        @test !any(h.reused || h.extrapolated for h in plain.history)
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, start, freq; kw..., ngstart = 3)
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, start, freq; kw..., ksng = 1)
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, start, freq; kw..., ncorrection = 5)
    end
    @testset "schedule" begin
        S = StellarAtmospheres
        reused(b; k = 4) = filter(i -> S.isreused(b, i; kantorovich = k, ngstart = 7, ngstep = 4), 1:24)
        @test reused(Tlusty208()) == [5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18, 19, 20, 21, 22, 23, 24]
        @test reused(Corrected()) == [5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18, 20, 21, 22, 24]
        @test reused(Corrected(); k = -10) == collect(11:24)
        @test isempty(reused(Corrected(); k = 0))
        @test filter(i -> S.isaccelerated(i; ngstart = 7, ngstep = 4), 1:20) == [7, 11, 15, 19]
        @test filter(i -> S.isaccelerated(i; ngstart = 7, ngstep = 0), 1:20) == [7]
        # for an error with two components the extrapolation from four iterates gives the limit
        x = [[1.0, 2.0, 3.0] .+ 0.5^k .* [1.0, -1.0, 0.5] .+ 0.8^k .* [0.3, 0.2, -0.4] for k in 0:3]
        @test S.extrapolate(x[4], x[3], x[2], x[1]) ≈ [1.0, 2.0, 3.0]
        @test S.extrapolate(x[1], x[1], x[1], x[1]) == x[1]
    end
end

# TLUSTY's collisional rates: blocks "input depth T ne", each followed by "lower upper up down" of every transition
function collisions(path)
    blocks = NamedTuple[]
    for f in split.(eachline(path))
        if endswith(f[1], ".5")
            push!(blocks, (input = f[1], T = parse(Float64, f[3]), ne = parse(Float64, f[4]), rows = NTuple{4,Float64}[]))
        else
            push!(blocks[end].rows, Tuple(parse.(Float64, f)))
        end
    end
    blocks
end

@testset "Collision rates" begin
    ref = collisions(joinpath(REF, "hhe", "collisions.txt"))
    atoms = Dict(name => (p = read(joinpath(REF, "hhe", name), Spec); assemble(p.spec; dir = REF, p.keywords...))
                 for name in unique(b.input for b in ref))
    index(a, l, u) = findlast(t -> t.lower == l && t.upper == u, a.transitions)

    @testset "against TLUSTY: $(b.input), T = $(round(Int, b.T))" for b in ref
        a = atoms[b.input]
        r = collide(a, b.ne, b.T)
        @test length(b.rows) == length(a.transitions)
        k = [index(a, Int(row[1]), Int(row[2])) for row in b.rows]
        @test all(isapprox.(r.up[k], [row[3] for row in b.rows]; rtol = 1e-11))
        @test all(isapprox.(r.down[k], [row[4] for row in b.rows]; rtol = 1e-11))
    end

    @testset "corrected behaviour: the merged level of hydrogen" begin
        b = ref[findfirst(b -> b.input == "hhe35nc.5", ref)]
        a = atoms[b.input]
        old = collide(a, b.ne, b.T)
        new = behaviour(() -> collide(a, b.ne, b.T), Corrected())
        for i in 1:8                                  # excitation into level 9 no longer ionizes as well
            cont, line = index(a, i, 10), index(a, i, 9)
            @test new.up[line] ≈ old.up[line] rtol = 1e-6
            @test new.up[cont] ≈ old.up[cont] - old.up[line] rtol = 1e-5
        end
        cont = index(a, 9, 10)                        # with its Boltzmann factors, the merged level ionizes less
        @test 0.9 * old.up[cont] < new.up[cont] < old.up[cont]
        χ = constants().EH / (constants().BOLTZMANN * b.T)
        w = first(occupy(b.ne, b.T))
        mean = sum(n^5 * w[n] for n in 9:80) / sum(n^2 * w[n] * exp(χ / n^2) for n in 9:80)
        @test new.up[cont] ≈ 5.465e-11 * sqrt(b.T) * mean * b.ne rtol = 1e-6
    end

    @testset "corrected behaviour: averaged n = 2 levels of He I" begin
        b = ref[findfirst(b -> b.input == "he1split.5", ref)]
        a = atoms[b.input]
        old = collide(a, b.ne, b.T)
        new = behaviour(() -> collide(a, b.ne, b.T), Corrected())
        triplet = index(a, 12, 13)                    # <2 trip> → <2 sing>: TLUSTY takes the ground state's rate
        @test new.up[triplet] > 1000 * old.up[triplet]
        @test new.up[index(a, 11, 13)] ≈ old.up[index(a, 11, 13)] rtol = 1e-6       # from the ground state itself
        @test new.up[index(a, 12, 14)] ≈ old.up[index(a, 12, 14)] rtol = 1e-6       # into n = 3
    end

    @testset "what is not ported" begin
        a = atoms["hhe35nc.5"]
        @test_throws ArgumentError collide(a, 1e14, 3e4; hcollisions = :przybilla)
        @test_throws ArgumentError collide(a, 1e14, 2e6)
    end
end

@testset "Collision rates of heavier elements" begin
    # a made-up Mg I and Mg II whose transitions take every general formula
    ref = collisions(joinpath(REF, "metals", "collisions.txt"))
    spec, kw = read(joinpath(REF, "metals", "toy.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    index(l, u) = findfirst(t -> t.lower == l && t.upper == u, a.transitions)
    element(t) = a.ions[t.ion].atom

    @testset "against TLUSTY: T = $(round(Int, b.T))" for b in ref
        r = collide(a, b.ne, b.T)
        @test length(b.rows) == count(t -> element(t) == 12, a.transitions)
        k = [index(Int(row[1]), Int(row[2])) for row in b.rows]
        @test sort!(unique(a.transitions[i].collision for i in k)) == 0:4
        @test all(isapprox.(r.up[k], [row[3] for row in b.rows]; rtol = 1e-11))
        @test all(isapprox.(r.down[k], [row[4] for row in b.rows]; rtol = 1e-11))
    end

    b = first(ref)

    @testset "corrected behaviour: the charge that binds the upper levels" begin
        old = collide(a, b.ne, b.T)
        new = behaviour(() -> collide(a, b.ne, b.T), Corrected())
        for (k, t) in enumerate(a.transitions)
            element(t) == 12 || continue
            if a.ions[t.ion].iz == 2 && !StellarAtmospheres.isline(t)    # Mg II: more excitation into the upper levels
                @test new.up[k] > old.up[k]
            else                                                        # the neutral ion and the lines are as before
                @test new.up[k] ≈ old.up[k] rtol = 1e-6
            end
        end
    end

    @testset "a line with collision code 0" begin
        t = a.transitions[index(40, 41)]
        zeroth = StellarAtmospheres.Transition(t.ion, t.lower, t.upper, t.mode, t.f, t.σ₀, t.c₀, 0, t.ν, t.νcut,
                                               t.points, t.profile, t.exact, t.sampling, t.data)
        @test_throws ArgumentError StellarAtmospheres.decode(StellarAtmospheres.Formula, zeroth, a.levels[40])
        formula, f = behaviour(() -> StellarAtmospheres.decode(StellarAtmospheres.Formula, zeroth, a.levels[40]), Corrected())
        @test formula == StellarAtmospheres.Regemorter(0.25) && f == t.f
    end

    @testset "codes -1 and -2, with a fitted Gaunt factor" begin
        S = StellarAtmospheres
        t = a.transitions[index(40, 41)]                       # a line: for ionizations they are not ported
        coded(code, c₀) = S.Transition(t.ion, t.lower, t.upper, t.mode, t.f, t.σ₀, c₀, code, t.ν, t.νcut, t.points,
                                       t.profile, t.exact, t.sampling, t.data)
        fitted, f = S.decode(S.Formula, coded(-1, 0.0), a.levels[40])
        @test fitted == S.Fitted() && f == t.f
        least, _ = S.decode(S.Formula, coded(-2, 0.3), a.levels[40])
        @test least == S.Regemorter(0.3)
        T = 1e4
        # u, E₁(u): the factor is 0.276 eᵘ E₁(u) up to u = 14, and a fit to it above
        for (u, E₁) in ((1.0, 0.21938393439552029), (10.0, 4.156968929685324e-6), (20.0, 9.835525290649882e-11))
            ḡ = u <= 14 ? 0.276 * exp(u) * E₁ : 0.066 * (1 + 1.5 / u) / sqrt(u)
            @test S.collide(fitted, T, u, f) ≈ 19.7363 / T^1.5 * exp(-u) / u * ḡ * f rtol = 1e-5
        end
    end

    @testset "what is not ported: code $code" for code in (-3, 5, 9, 10, 1000)
        t = a.transitions[index(40, 44)]
        other = StellarAtmospheres.Transition(t.ion, t.lower, t.upper, t.mode, t.f, t.σ₀, t.c₀, code, t.ν, t.νcut,
                                              t.points, t.profile, t.exact, t.sampling, t.data)
        @test_throws ArgumentError StellarAtmospheres.decode(StellarAtmospheres.Formula, other, a.levels[40])
    end
end

@testset "Statistical equilibrium" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)
    freq = sample(spec, a; kw...)
    pairs = Dict((t.lower, t.upper) => k for (k, t) in enumerate(a.transitions))
    lines = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "statistics.txt"))))
    with(m, pop) = Model(m.dm, m.temp, m.elec, m.dens; totn = m.totn, zd = m.zd, popul = pop)

    # against TLUSTY: the rates and populations of two successive iterations, started from the LTE model
    for (case, iterations, options) in (("default", 2, (;)), ("zero", 2, (; popzero = 3e-9, popzero2 = 1e-2)),
                                        ("plain", 1, (; precond = nothing)))
        m, previous = model, nothing
        for iteration in 1:iterations
            R = irradiate(Feautrier(), spec, a, m, freq; previous, options...)
            pop = populate(a, abund, m, R; options...)
            theirs = filter(l -> l[1] == case && l[2] == string(iteration), lines)
            listed, differences = Set{Tuple{Int,Int}}(), Float64[]
            for l in theirs
                if l[3] == "R"
                    id, i, j = parse.(Int, l[4:6])
                    k = pairs[(i, j)]
                    push!(listed, (k, id))
                    push!(differences, abs(R.up[k, id] / parse(Float64, l[7]) - 1),
                          abs(R.down[k, id] / parse(Float64, l[8]) - 1))
                else
                    id, i = parse.(Int, l[4:5])
                    p = parse(Float64, l[6])
                    push!(differences, p == 0 ? abs(pop[i, id]) : abs(pop[i, id] / p - 1))
                end
            end
            @test maximum(differences) < 1e-7            # TLUSTY's radiation field is only good to 5e-9
            depths = unique(last.(listed))
            @test all(iszero(R.up[k, id]) && iszero(R.down[k, id])
                      for k in axes(R.up, 1), id in depths if (k, id) ∉ listed)
            m, previous = with(m, pop), R
        end
    end

    R = irradiate(Feautrier(), spec, a, model, freq)
    pop = populate(a, abund, model, R)
    @test size(R.up) == size(R.down) == (length(a.transitions), length(model.dm))
    @test all(>=(0), pop)
    @test all(iszero, R.up[[k for (k, t) in enumerate(a.transitions) if isline(t)], :])      # detailed balance
    # the atoms of each element are conserved, those above the explicit levels included
    for id in (1, 40, 70)
        ne, T = model.elec[id], model.temp[id]
        _, wn = StellarAtmospheres.weigh(a, ne, T)
        _, usum, _ = StellarAtmospheres.balance(a, ne, T, wn)
        for atom in (1, 2)
            ions = [(k, i) for (k, i) in enumerate(a.ions) if i.atom == atom]
            span = first(ions)[2].nfirst:last(ions)[2].nnext
            total = model.dens[id] / abund.wmm[id] / abund.ytot[id] * abund.abundance[atom, id]
            @test sum(pop[span, id]) + sum(ne * usum[k] * pop[i.nnext, id] for (k, i) in ions) ≈ total rtol = 1e-10
        end
    end

    @test_throws ArgumentError irradiate(Feautrier(), spec, a, model, freq; precond = :tridiagonal)
    @test_throws ArgumentError populate(a, abund, model, R; refmode = :highest)
    @test_throws ArgumentError populate(a, abund, model, R; ltedepth = 10)
    @test_throws DimensionMismatch populate(a, abund, model, Rates(R.up[:, 1:2], R.down[:, 1:2]))
end

@testset "Rate sums of the linearization" begin
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)
    freq = sample(spec, a; kw...)
    pairs = Dict((t.lower, t.upper) => k for (k, t) in enumerate(a.transitions))
    lines = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "kinetics.txt"))))
    with(m, pop) = Model(m.dm, m.temp, m.elec, m.dens; totn = m.totn, zd = m.zd, popul = pop)

    # the level groups: H n = 5 to 9, and in He the singlets and triplets of n = 3 and 4 and n = 5 to 14 of He II
    groups = lump(a)
    @test length(groups) == 19 && reduce(vcat, groups) == eachindex(a.levels)
    @test groups[[5, 12, 13, 18]] == [5:9, 16:21, 22:24, 29:38]
    ng = length(groups)

    # the shares of a group in its total, and nothing for an empty one
    pop = collect(Float64, eachindex(a.levels))
    pop[29:38] .= 0
    R = relate(a, groups, 3e4, 1e14, pop)
    @test size(R) == (2 + ng, 2 + length(a.levels))
    @test R[1, 1] == R[2, 2] == 1 && all(iszero, R[3:end, 1:2])
    @test R[2+5, 2+5:2+9] ≈ (5:9) ./ sum(5:9) && sum(R[2+5, :]) ≈ 1
    @test all(iszero, R[2+18, :])

    # against TLUSTY: the first linearization, after two lambda iterations from the LTE model
    for (case, options) in (("default", (;)), ("zero", (; popzero = 3e-9, popzero2 = 1e-2)))
        m, basis, previous = model, model, nothing
        for iteration in 1:2
            previous = irradiate(Feautrier(), spec, a, m, freq; previous, options...)
            basis, m = m, with(m, populate(a, abund, m, previous; options...))
        end
        if case == "zero"
            # TLUSTY then empties the levels that are negligible at every depth (PZERT), which the package does not yet
            for atom in 1:2
                span = findall(l -> l.atom == atom, a.levels)
                largest = vec(maximum(view(m.popul, span, :), dims = 1))
                for n in span
                    maximum(m.popul[n, :] ./ largest) < 1e5 * options.popzero && (m.popul[n, :] .= 0)
                end
            end
        end
        e = integrate(Feautrier(), spec, a, abund, m, freq; previous, reference = basis.popul, options...)
        k = e.kinetics
        @test e.levels == groups && size(k.B) == (2 + ng, ng, length(m.dm))

        theirs(tag) = (l for l in lines if l[1] == case && l[2] == tag)
        depths = unique(parse(Int, l[3]) for l in theirs("INT"))
        numbers(l) = parse.(Float64, l[6:end])
        relative(x, y) = y == 0 ? abs(x) : abs(x / y - 1)

        errors, listed = Float64[], Set{Tuple{Int,Int}}()
        for l in theirs("RATE")
            id, i, j = parse.(Int, l[3:5])
            t = pairs[(i, j)]
            push!(listed, (t, id))
            up, down, slope = numbers(l)
            append!(errors, relative.((k.rates.up[t, id], k.rates.down[t, id], k.slope[t, id]), (up, down, slope)))
        end
        # TLUSTY's radiation field is only good to a few 1e-9; with emptied levels some rates nearly cancel
        @test maximum(errors) < (case == "zero" ? 1e-6 : 1e-7)
        @test all(iszero(k.rates.up[t, id]) && iszero(k.rates.down[t, id])
                  for t in axes(k.rates.up, 1), id in depths if (t, id) ∉ listed)

        B, rows = zeros(2 + ng, ng, length(m.dm)), zeros(2 + ng, 5, length(m.dm))
        for l in theirs("APT")
            id, g = parse.(Int, l[3:4])
            B[1:2, g, id] .= numbers(l)
        end
        for l in theirs("APP")
            id, v, g = parse.(Int, l[3:5])
            B[2+v, g, id] = only(numbers(l))
        end
        for l in theirs("REP")
            id, g = parse.(Int, l[3:4])
            rows[2+g, :, id] .= numbers(l)
        end
        blocks = (e.integral.B, e.differential.B, e.differential.A, e.hydrostatic.B, e.hydrostatic.A)
        for id in depths
            for v in (1:1, 2:2, 3:2+ng)           # the rate equations: by T, by ne and by the populations
                @test isapprox(k.B[v, :, id], B[v, :, id]; rtol = 1e-6)
            end
            for (c, block) in enumerate(blocks)   # the other equations, by the populations
                @test isapprox(block[3:end, id], rows[3:end, c, id]; rtol = 1e-6)
            end
        end

        # the columns of the temperature and the electron density, and the sums themselves
        sums = Dict("INT" => (e.integral.value, (e.integral.B, 1), (e.integral.B, 2)),
                    "DIF" => (e.differential.value, (e.differential.B, 1), (e.differential.B, 2),
                              (e.differential.A, 1), (e.differential.A, 2), (e.density, 1), (e.density, 2)),
                    "HYD" => (e.hydrostatic.value, (e.hydrostatic.B, 1), (e.hydrostatic.B, 2), (e.hydrostatic.A, 1),
                              (e.hydrostatic.A, 2)))
        for (tag, mine) in sums, l in theirs(tag)
            id = parse(Int, l[3])
            for (c, y) in enumerate(numbers(l))
                x = mine[c] isa Tuple ? mine[c][1][mine[c][2], id] : mine[c][id]
                @test isapprox(x, y; rtol = 1e-5, atol = 1e-12)     # the net cooling cancels to one part in 10³
            end
        end
    end

    # the lines must be in detailed balance, and the reference populations must fit the model
    e = integrate(Feautrier(), spec, a, abund, model, freq)
    @test e.kinetics.B isa Array{Float64,3} && length(e.levels) == ng
    @test_throws DimensionMismatch integrate(Feautrier(), spec, a, abund, model, freq; reference = model.popul[:, 1:2])
    lte = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
    @test integrate(Feautrier(), lte, assemble(lte; dir = REF), compose(lte; dir = REF), model,
                    sample(lte, assemble(lte; dir = REF))).kinetics === nothing
end

@testset "Linearized rate equations" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)
    freq = sample(spec, a; kw...)
    lines = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "nlte.txt"))))
    with(m, pop) = Model(m.dm, m.temp, m.elec, m.dens; totn = m.totn, zd = m.zd, popul = pop)
    nf, ng = 9, 19
    nv, nd = nf + 3 + ng, length(model.dm)

    for (case, options) in (("default", (;)), ("zero", (; popzero = 3e-9, popzero2 = 1e-2)))
        m, basis, previous = model, model, nothing
        for iteration in 1:2
            previous = irradiate(Feautrier(), spec, a, m, freq; previous, options...)
            basis, m = m, with(m, populate(a, abund, m, previous; options...))
        end
        # TLUSTY takes the depth forms of the radiative equilibrium from the populations that entered the last lambda
        # iteration, and then empties the levels that are negligible at every depth (PZERT)
        first_forms = integrate(Feautrier(), spec, a, abund, basis, freq; previous, options...)
        if case == "zero"
            for atom in 1:2
                span = findall(l -> l.atom == atom, a.levels)
                largest = vec(maximum(view(m.popul, span, :), dims = 1))
                for n in span
                    maximum(m.popul[n, :] ./ largest) < 1e5 * options.popzero && (m.popul[n, :] .= 0)
                end
            end
        end
        l = linearize(Feautrier(), spec, a, abund, m, freq; previous, reference = basis.popul,
                      forms = (first_forms.reint, first_forms.redif), options...)
        @test size(l.rhs) == (nv, nd) && size(l.equilibrium.kinetics.J) == (nf, ng, nd)

        theirs(tag) = (x for x in lines if x[1] == tag && x[2] == case)
        depths = unique(parse(Int, x[3]) for x in theirs("B"))
        blocks = Dict(tag => zeros(nv, nv, nd) for tag in ("A", "B", "C"))
        for (tag, block) in blocks, x in theirs(tag)
            id, i, j = parse.(Int, x[3:5])
            block[i, j, id] = parse(Float64, x[6])
        end
        rhs = zeros(nv, nd)
        for x in theirs("V")
            id, i = parse.(Int, x[3:4])
            rhs[i, id] = parse(Float64, x[5])
        end

        # an element agrees, or what it adds to its equation is nothing next to the largest term of that equation. The
        # right-hand sides of the transfer equations are what rounding leaves of the formal solution, and the row of a
        # group without atoms holds only its diagonal in the package.
        wrong = Tuple{String,Int,Int,Int}[]
        for id in depths, i in 1:nv
            i > nf + 3 && l.ψ[i, id] == 0 && continue
            columns = (("A", l.matrix.A, max(id - 1, 1)), ("B", l.matrix.B, id), ("C", l.matrix.C, min(id + 1, nd)))
            largest = maximum(abs(blocks[tag][i, j, id] * l.ψ[j, at]) for (tag, _, at) in columns, j in 1:nv)
            for (tag, mine, at) in columns, j in 1:nv
                max(i, j) > nf + 3 || continue
                x, y = mine[i, j, id], blocks[tag][i, j, id]
                isapprox(x, y; rtol = 1e-4) || abs((x - y) * l.ψ[j, at]) <= 1e-8 * largest ||
                    push!(wrong, (tag, id, i, j))
            end
            i > nf || continue
            x, y = l.rhs[i, id], rhs[i, id]
            isapprox(x, y; rtol = 1e-4) || abs(x - y) <= 1e-5 * largest || push!(wrong, ("V", id, i, 0))
        end
        @test isempty(wrong)

        c = solve(l)
        ψ = zeros(nv, nd)
        for x in theirs("Z")
            ψ[:, parse(Int, x[3])] .= parse.(Float64, x[4:end])
        end
        present = ψ .!= 0
        @test maximum(abs, c.ψ[present] ./ ψ[present] .- 1) < 1e-4
        # a group without atoms gets no correction
        @test all(iszero(c.δ[i, id]) for i in nf+4:nv, id in 1:nd if l.ψ[i, id] == 0)
    end

    # with the correct behaviour, the derivatives of the upward rates keep the occupation probabilities
    m, l = model, linearize(Feautrier(), spec, a, abund, model, freq)
    corrected = behaviour(Corrected()) do
        linearize(Feautrier(), spec, a, abund, model, freq)
    end
    @test all(isfinite, corrected.matrix.B) && all(isfinite, corrected.rhs)
    @test isapprox(solve(corrected).ψ, solve(l).ψ; rtol = 1e-2)
end

@testset "Non-LTE iterations" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    lte = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)        # TLUSTY's LTE model, from which its own run starts
    theirs = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)     # and its converged non-LTE model
    agrees(m) = all(all(isapprox.(getfield(m, f), getfield(theirs, f); rtol = 1e-5)) for f in (:temp, :elec, :dens)) &&
                all(isapprox.(m.popul, theirs.popul; rtol = 1e-4))

    c = converge(Feautrier(), spec, a, abund, lte, freq; kw...)
    @testset "against TLUSTY" begin
        @test c.converged && c.start === nothing
        # the largest relative changes of all variables and of the temperature in TLUSTY's log, to three digits
        changes = [0.613, 0.343, 0.268, 0.191, 0.147, 0.12, 0.0934, 0.0632, 0.0453, 0.0321, 0.0263, 0.0161, 0.0101,
                   0.00639, 0.00607, 0.00375, 0.00231, 0.00148, 0.00131, 0.000808]
        temperature = [0.0515, 0.0112, 0.00424, 0.00169, 0.0011, 7.59e-4, 6.13e-4, 6.79e-4, 4.08e-4, 2.72e-4, 1.55e-4,
                       2.17e-4, 1.19e-4, 8.08e-5, 7.03e-5, 5.62e-5, 3.17e-5, 2.12e-5, 1.96e-5, 9.73e-6]
        @test length(c.history) == length(changes)
        @test all(isapprox.([h.change for h in c.history], changes; rtol = 1e-2))
        @test all(isapprox.([h.temperature for h in c.history], temperature; rtol = 5e-2))
        @test findall(h -> h.reused, c.history) == [5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18, 19, 20]
        @test findall(h -> h.extrapolated, c.history) == [7, 11, 15, 19]
        @test agrees(c.model)
        @test c.radiation.J == solve(Feautrier(), spec, a, c.model, freq; kw...).J
    end
    @testset "LTE to non-LTE in memory" begin
        chain = converge(Feautrier(), spec, a, abund, freq; kw...)
        @test chain.converged && chain.start.converged && length(chain.start.history) == 11
        @test chain.start.start === nothing
        @test all(isapprox.(chain.start.model.temp, lte.temp; rtol = 3e-6))
        @test length(chain.history) == length(c.history)
        @test agrees(chain.model)
    end
    @testset "emptied levels" begin
        # a raised cutoff empties four levels of He I after the first iteration and leaves others out of the rates; TLUSTY
        # then stops improving at 0.003 and runs to the limit of 30 iterations
        cut = converge(Feautrier(), spec, a, abund, lte, freq; kw..., popzero = 3e-13)
        @test !cut.converged && length(cut.history) == 30
        changes = [4.47, 0.275, 0.237, 0.193, 0.177, 0.156, 0.118, 0.0881, 0.0682, 0.0519, 0.0295, 0.0181, 0.0118,
                   0.00865, 0.00845, 0.00619, 0.00494, 0.00422, 0.00427, 0.00363, 0.00341, 0.00327, 0.00332, 0.00313,
                   0.00309, 0.00306, 0.00319, 0.00309, 0.00308, 0.00306]
        @test all(isapprox.([h.change for h in cut.history], changes; rtol = 1e-2))
        @test count(iszero, cut.model.popul) == 152         # the number of empty levels in TLUSTY's model
    end
    @testset "corrected behaviour" begin
        corrected = behaviour(Corrected()) do
            converge(Feautrier(), spec, a, abund, lte, freq; kw...)
        end
        @test corrected.converged
        @test all(isapprox.(corrected.model.temp, c.model.temp; rtol = 1e-2))
    end
    @testset "without iterations" begin
        # niter = 0: TLUSTY's formal solution alone, after all the Λ iterations of its only iteration
        once = converge(Feautrier(), spec, a, abund, lte, freq; kw..., niter = 0)
        first = read(joinpath(REF, "hhe", "hhe35nc0.7"), Model)
        @test isempty(once.history) && !once.converged
        @test all(all(isapprox.(getfield(once.model, f), getfield(first, f); rtol = 1e-5)) for f in (:temp, :elec, :dens))
        @test all(isapprox.(once.model.popul, first.popul; rtol = 1e-4))
    end
    @testset "settings of the iterations" begin
        one = converge(Feautrier(), spec, a, abund, lte, freq; kw..., niter = 1)
        @test !one.converged && length(one.history) == 1
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, lte, freq; kw..., nλ = 0)
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, lte, freq; kw..., nλ = 7)
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, lte, freq; kw..., zeroiter = 0)
    end
end

@testset "Iterations with lines" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    theirs(name) = read(joinpath(REF, "hhe", "hhe35$name.7"), Model)
    agrees(m, t) = all(all(isapprox.(getfield(m, f), getfield(t, f); rtol = 1e-5)) for f in (:temp, :elec, :dens)) &&
                   all(isapprox.(m.popul, t.popul; rtol = 2e-4, atol = 1e-10))

    # the three runs of TLUSTY, from the specification alone
    c = converge(Feautrier(), spec; dir = REF, kw...)
    @testset "the chain against TLUSTY" begin
        @test c.converged && c.start.converged && c.start.start.converged && c.start.start.start === nothing
        @test length.((c.start.start.history, c.start.history, c.history)) == (11, 20, 28)
        # the largest relative changes of all variables in TLUSTY's log of the run with lines, to three digits
        changes = [1.16, 0.714, 0.938, 3.32, 4.55, 4.15, 0.188, 0.105, 0.0849, 0.0696, 0.0494, 0.0389, 0.032, 0.0262,
                   0.0231, 0.0178, 0.0142, 0.0113, 0.0101, 0.00755, 0.00585, 0.00452, 0.00379, 0.00278, 0.00211,
                   0.0016, 0.00135, 0.000979]
        @test all(isapprox.([h.change for h in c.history], changes; rtol = 1e-2))
        @test agrees(c.start.start.model, theirs("lt"))
        @test agrees(c.start.model, theirs("nc"))
        @test agrees(c.model, theirs("nl"))
    end

    @testset "lines and profiles" begin
        a = assemble(spec; dir = REF, kw...)
        abund = compose(spec; dir = REF, kw...)
        freq = sample(spec, a; kw...)
        model = theirs("nc")
        selected, profiles = select(Feautrier(), spec, a, model, freq,
                                    tabulate(spec, a, abund, model, freq; kw...); kw...)
        first_(f; kws...) = converge(Feautrier(), spec, a, abund, model, f; kw..., niter = 1, kws...)
        # the iterations select the lines themselves, unless the profiles of the grid are given
        @test first_(freq).model.temp == first_(selected; profiles).model.temp
        # with the corrected behaviour every model has its own profiles
        second(held) = converge(Feautrier(), spec, a, abund, model, selected; kw..., niter = 2, profiles = held)
        try
            behaviour!(Corrected())
            own, kept = second(nothing), second(profiles)
            @test all(h -> isfinite(h.change), own.history)
            @test own.model.temp != kept.model.temp
        finally
            behaviour!(Tlusty208())
        end
    end
end

@testset "Line rates" begin
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)
    grid = sample(spec, a; kw...)
    all_ = tabulate(spec, a, abund, model, grid; kw...)
    freq, profiles = select(Feautrier(), spec, a, model, grid, all_; kw...)
    pairs = Dict((t.lower, t.upper) => k for (k, t) in enumerate(a.transitions))
    reference = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "rates.txt"))))
    with(m, pop) = Model(m.dm, m.temp, m.elec, m.dens; totn = m.totn, zd = m.zd, popul = pop)

    # the largest differences of the rates R and populations from those that TLUSTY lists for a case and iteration
    function compare(case, iteration, R, pop)
        theirs = filter(l -> l[2] == case && l[3] == string(iteration), reference)
        rates, populations = Float64[], Float64[]
        for l in theirs
            if l[1] == "R"
                id, i, j = parse.(Int, l[4:6])
                k = pairs[(i, j)]
                push!(rates, abs(R.up[k, id] / parse(Float64, l[7]) - 1),
                      abs(R.down[k, id] / parse(Float64, l[8]) - 1))
            else
                id, i = parse.(Int, l[4:5])
                p = parse(Float64, l[6])
                push!(populations, p == 0 ? abs(pop[i, id]) : abs(pop[i, id] / p - 1))
            end
        end
        length(rates), maximum(rates), maximum(populations)
    end

    @testset "against TLUSTY" begin
        for (case, iterations, count_, options) in (("default", 2, 1044, (;)), ("plain", 1, 1044, (; precond = nothing)))
            m, previous = model, nothing
            for iteration in 1:iterations
                R = irradiate(Feautrier(), spec, a, m, freq; previous, profiles, kw..., options...)
                pop = populate(a, abund, m, R; kw..., options...)
                n, rates, populations = compare(case, iteration, R, pop)
                @test n == count_ && rates < 1e-7
                @test populations < 1e-7
                m, previous = with(m, pop), R
            end
        end
    end

    @testset "merged superlines" begin
        # the profiles that TLUSTY would store if it used the right index; its other profiles as they are
        fixed = behaviour(() -> tabulate(spec, a, abund, model, grid; kw...), Corrected())
        _, stored = select(Feautrier(), spec, a, model, grid, fixed; kw...)
        σ = copy(profiles.σ)
        super = [e for e in eachindex(profiles.line)
                 if a.transitions[profiles.transitions[profiles.line[e]]].data.superline !== nothing]
        σ[super, :] = stored.σ[super, :]
        mixed = LineProfiles(profiles.transitions, profiles.start, profiles.line, σ)
        R = irradiate(Feautrier(), spec, a, model, freq; profiles = mixed, kw...)
        pop = populate(a, abund, model, R; kw...)
        n, rates, populations = compare("superlines", 1, R, pop)
        @test n == 18 && rates < 1e-4                   # the mesh of a superline ends at another point
        @test populations < 1e-6
    end

    @testset "sums of the linearization" begin
        m, basis, previous = model, model, nothing
        for iteration in 1:2
            previous = irradiate(Feautrier(), spec, a, m, freq; previous, profiles, kw...)
            basis, m = m, with(m, populate(a, abund, m, previous; kw...))
        end
        o, e = S.prepare(Feautrier(), spec, a, abund, m, freq; previous, reference = basis.popul, profiles,
                         kept = 1:length(freq), kw...)
        k, ng = e.kinetics, length(e.levels)
        lines = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "sums.txt"))))
        theirs(tag) = (l for l in lines if l[1] == tag)
        numbers(l, first_ = 5) = parse.(Float64, l[first_:end])
        relative(x, y) = y == 0 ? abs(x) : abs(x / y - 1)
        depths = (10, 35)

        errors, listed, radiative = Float64[], Set{Tuple{Int,Int}}(), 0
        for l in theirs("RATE")
            id, i, j = parse.(Int, l[2:4])
            t = pairs[(i, j)]
            push!(listed, (t, id))
            isline(a.transitions[t]) && (radiative += 1)
            append!(errors, relative.((k.rates.up[t, id], k.rates.down[t, id], k.slope[t, id]), numbers(l)))
        end
        @test radiative == 2 * 137
        @test maximum(errors) < 1e-6            # the two lambda iterations amplify the round-off of lines
        @test all(iszero(k.rates.up[t, id]) for t in axes(k.rates.up, 1), id in depths if (t, id) ∉ listed)

        B, J, rows = zeros(2 + ng, ng, length(m.dm)), zeros(length(e.points), ng, length(m.dm)),
                     zeros(2 + ng, 5, length(m.dm))
        for l in theirs("APT")
            id, g = parse.(Int, l[2:3])
            B[1:2, g, id] .= numbers(l)
        end
        for l in theirs("APP")
            id, v, g = parse.(Int, l[2:4])
            B[2+v, g, id] = only(numbers(l))
        end
        for l in theirs("J")
            id, ij, g = parse.(Int, l[2:4])
            J[findfirst(==(ij), e.points), g, id] = only(numbers(l))
        end
        for l in theirs("REP")
            id, g = parse.(Int, l[2:3])
            rows[2+g, :, id] .= numbers(l)
        end
        blocks = (e.integral.B, e.differential.B, e.differential.A, e.hydrostatic.B, e.hydrostatic.A)
        for id in depths
            for v in (1:1, 2:2, 3:2+ng)           # the rate equations: by T, by ne and by the populations
                @test isapprox(k.B[v, :, id], B[v, :, id]; rtol = 1e-5)
            end
            @test isapprox(k.J[:, :, id], J[:, :, id]; rtol = 1e-7)     # and by the linearized mean intensities
            for (c, block) in enumerate(blocks)   # the other equations, by the populations
                @test isapprox(block[3:end, id], rows[3:end, c, id]; rtol = 1e-6)
            end
        end

        # the columns of the temperature and the electron density, and the sums themselves
        sums = Dict("INT" => (e.integral.value, (e.integral.B, 1), (e.integral.B, 2)),
                    "DIF" => (e.differential.value, (e.differential.B, 1), (e.differential.B, 2),
                              (e.differential.A, 1), (e.differential.A, 2), (e.density, 1), (e.density, 2)),
                    "HYD" => (e.hydrostatic.value, (e.hydrostatic.B, 1), (e.hydrostatic.B, 2), (e.hydrostatic.A, 1),
                              (e.hydrostatic.A, 2)))
        for (tag, mine) in sums, l in theirs(tag)
            id = parse(Int, l[2])
            for (c, y) in enumerate(numbers(l))
                x = mine[c] isa Tuple ? mine[c][1][mine[c][2], id] : mine[c][id]
                @test isapprox(x, y; rtol = 1e-5, atol = 1e-12)
            end
        end

        # the opacities of single frequencies and their derivatives
        for l in theirs("OPAC")
            ij, id = parse.(Int, l[2:3])
            v = numbers(l, 4)
            @test isapprox([o.χ[ij, id], o.η[ij, id], o.σ[ij, id]], v[1:3]; rtol = 1e-7)
            @test isapprox(o.dχ[1:2, id, ij], v[[4, 6]]; rtol = 1e-4)
            @test isapprox(o.dη[1:2, id, ij], v[[5, 7]]; rtol = 1e-4)
            @test isapprox(o.dχ[3:end, id, ij], v[8:7+ng]; rtol = 1e-7)
            @test isapprox(o.dη[3:end, id, ij], v[8+ng:7+2ng]; rtol = 1e-7)
        end
    end

    @testset "linearized equations" begin
        entries = split.(filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "matrix.txt"))))
        nd, nf, lined, full = length(model.dm), 16, 10:16, 30
        for case in ("lines", "lte")
            if case == "lines"
                m, basis, previous = model, model, nothing
                for iteration in 1:2
                    previous = irradiate(Feautrier(), spec, a, m, freq; previous, profiles, kw...)
                    basis, m = m, with(m, populate(a, abund, m, previous; kw...))
                end
                l = linearize(Feautrier(), spec, a, abund, m, freq; previous, reference = basis.popul, profiles, kw...)
            else                    # TLUSTY starts from the LTE populations, and takes its profiles from them
                lte = S.thermalize(spec)
                pop = reduce(hcat, [populate(a, abund, id, model.elec[id], model.temp[id],
                                             model.dens[id] / abund.wmm[id]) for id in 1:nd])
                m = with(model, pop)
                f, p = select(Feautrier(), lte, a, model, grid, tabulate(lte, a, abund, m, grid; kw...); kw...)
                l = linearize(Feautrier(), lte, a, abund, m, f; profiles = p, kw...)
            end
            nv = size(l.rhs, 1)
            @test nv == (case == "lines" ? 38 : 24) && length(l.equilibrium.points) == nf

            theirs(tag) = (x for x in entries if x[1] == tag && x[2] == case)
            blocks = Dict(tag => zeros(nv, nv, nd) for tag in ("A", "B", "C"))
            for (tag, block) in blocks, x in theirs(tag)
                id, i, j = parse.(Int, x[3:5])
                block[i, j, id] = parse(Float64, x[6])
            end
            rhs = zeros(nv, nd)
            for x in theirs("V")
                id, i = parse.(Int, x[3:4])
                rhs[i, id] = parse(Float64, x[5])
            end

            # an element agrees, or what it adds to its equation is nothing next to the largest term of that equation
            wrong = Tuple{String,Int,Int,Int}[]
            for id in (1, full, 53), i in 1:nv
                columns = (("A", l.matrix.A, max(id - 1, 1)), ("B", l.matrix.B, id),
                           ("C", l.matrix.C, min(id + 1, nd)))
                largest = maximum(abs(mine[i, j, id] * l.ψ[j, at]) for (_, mine, at) in columns, j in 1:nv)
                for (tag, mine, at) in columns, j in 1:nv
                    i in lined || j in lined || (id == full && i > nf + 3) || continue
                    x, y = mine[i, j, id], blocks[tag][i, j, id]
                    isapprox(x, y; rtol = 1e-5) || abs((x - y) * l.ψ[j, at]) <= 1e-6 * largest ||
                        push!(wrong, (tag, id, i, j))
                end
                x, y = l.rhs[i, id], rhs[i, id]
                isapprox(x, y; rtol = 1e-4) || abs(x - y) <= 1e-5 * largest || push!(wrong, ("V", id, i, 0))
            end
            @test isempty(wrong)

            c = solve(l; kw...)
            for x in theirs("Z")
                id, ψ = parse(Int, x[3]), parse.(Float64, x[4:end])
                @test isapprox(c.ψ[:, id] ./ ψ, ones(nv); norm = v -> maximum(abs, v), rtol = 1e-4)
            end
        end
    end

    @testset "what the rates hold" begin
        R = irradiate(Feautrier(), spec, a, model, freq; profiles, kw...)
        lines = findall(isline, a.transitions)
        radiative = filter(k -> a.transitions[k].mode != 0, lines)
        @test radiative == sort(profiles.transitions)
        @test all(iszero, R.up[setdiff(lines, radiative), :])          # collisions only
        @test all(!iszero, R.up[radiative, 35])
        # the sums of the linearization take these lines, and compute their profiles unless given
        @test integrate(Feautrier(), spec, a, abund, model, grid; kw...).hydrostatic.value ==
              integrate(Feautrier(), spec, a, abund, model, grid; profiles = all_, kw...).hydrostatic.value
        # without a model the stages before the lines come first, which need other atoms and frequencies
        @test_throws ArgumentError converge(Feautrier(), spec, a, abund, freq; kw...)
        # without profiles those of the model are computed, unselected
        @test irradiate(Feautrier(), spec, a, model, grid; kw...).up ==
              irradiate(Feautrier(), spec, a, model, grid; profiles = all_, kw...).up
    end
end

@testset "Opacity sampling" begin
    # The made-up Mg of the line test again, with the lines of the sampled grid, TLUSTY's one for each line and
    # continuum edge, and a microturbulence of 2 km/s, from the LTE model. TLUSTY, like this, ends at its limit of 30
    # iterations unconverged.
    spec, kw = read(joinpath(REF, "metals", "toysamp.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    freq = sample(spec, atoms; kw...)
    @test freq.treatment isa StellarAtmospheres.Sampled
    @test issorted(freq.ν; rev = true) && length(freq) == 5480 && length(StellarAtmospheres.nodes(freq)) == 1159
    theirs = read(joinpath(REF, "metals", "toysamp.7"), Model)
    c = converge(Feautrier(), spec, atoms, abund, read(joinpath(REF, "metals", "toylt.7"), Model), freq; kw...)
    @test length(c.history) == 30 && !c.converged
    for field in (:dm, :temp, :elec, :dens)
        @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
    end
end

@testset "Iron levels with pre-calculated cross-sections" begin
    # A made-up Fe III with three tables of cross-sections (`ibf` 62, a file for each ion) and lines with opacity
    # distribution functions (`mode` -3, which the LTE-grey model does not have, as no opacity sampling is on): the
    # LTE model of TLUSTY, in 19 iterations.
    spec, kw = read(joinpath(REF, "iron", "toyiron.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    tables = [t.data.xsection for t in atoms.transitions if !isline(t) && t.data.xsection isa Precomputed]
    @test length(tables) == 3 && all(x -> issorted(x.ν; rev = true), tables)
    # the table has its own onset, below the energy of the level (3.5e15 Hz is below the edge of 7.4e15 Hz)
    itr = findfirst(t -> !isline(t) && t.data.xsection isa Precomputed, atoms.transitions)
    @test absorb(atoms, itr, 7.2e15) > 0 && absorb(atoms, itr, 6.0e15) == 0
    # between two points that are not zero it is interpolated in the logarithms of both
    x = (log10(8.0e15) - log10(6.99693230e15)) / (log10(8.20225690e15) - log10(6.99693230e15))
    @test absorb(atoms, itr, 8.0e15) ≈ 1e-18 * 10^(log10(3.942) + x * (log10(10.51) - log10(3.942))) rtol = 2e-6
    @test_throws ArgumentError assemble(Spec(spec.object, spec.lte, spec.ltgrey, spec.keywordfile, spec.nfread, spec.iabset,
        spec.pfmode, spec.abundances, [i.extra isa ODFSpec ? IonSpec(i.atom, i.charge, i.nlevels, i.ilast, i.ilvlin, i.nonstd,
        i.label, i.file, ODFSpec(0, 0, "", "", ""), i.lte) : i for i in spec.ions]); dir = REF, kw...)
    c = converge(Feautrier(), spec; dir = REF, kw...)
    theirs = read(joinpath(REF, "iron", "toyiron.7"), Model)
    @test c.converged && length(c.history) == 19
    changes = [10.2, 4.4, 2.02, 0.616, 0.346, 0.293, 0.096, 0.0961, 0.0252, 0.00584, 0.122, 0.0858, 0.02, 0.00333, 0.121,
               0.0858, 0.02, 0.00339, 0.000245]
    @test all(isapprox.([h.change for h in c.history], changes; rtol = 5e-3))
    for field in (:dm, :temp, :elec, :dens)
        @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
    end
end

@testset "Iron lines of opacity sampling" begin
    S = StellarAtmospheres
    gam, lin = joinpath(REF, "data", "toyfe.gam"), joinpath(REF, "data", "toyfe.lin")

    @testset "the files of Kurucz" begin
        levels = read(gam, S.IronLevels)
        @test length(levels.even.E) == 8 && length(levels.odd.E) == 6
        @test levels.even.g[1:4] == [5, 7, 3, 9] && levels.odd.g == [5, 7, 3, 7, 9, 5]       # 2J + 1
        @test levels.even.E[5] == 21000 && !levels.even.observed[5] && all(levels.even.observed[[1:4; 6:8]])
        @test levels.odd.E[4] == 186000 && !levels.odd.observed[4]                          # a negative energy is a calculated one
        @test (levels.even.A[2], levels.even.S[2], levels.even.W[2]) == (1.8e8, 4.0e-15, 1.4e-31)
        lines = read(lin, S.IronLines)
        @test length(lines) == 50 && issorted(lines.λ) && lines.λ[1] == 20.0 && lines.λ[end] == 900.0
        k = findfirst(==(41.3223), lines.λ)
        @test lines.loggf[k] == -12.0 && (lines.even[k], lines.odd[k]) == (1, 6) && lines.flag[k] == 0
        @test any(==(1), lines.flag) && read(lin, S.IronLines, Float32).loggf[k] == -12.0f0
    end

    @testset "the function of Traving" begin
        # VOIGTE of TLUSTY, in single-precision arguments, at the points of its five branches
        for (a, v, h) in ((0.01, 2.0, 2.06200485914883e-2), (0.05, 8.0, 4.51507264963406e-4), (0.1, 1.0, 3.72862390626938e-1),
                          (0.2, 5.0, 4.81140869565100e-3), (0.5, 0.0, 6.18605475660373e-1), (0.5, 2.0, 1.03070665776270e-1),
                          (1.0, 3.0, 6.50905506410992e-2), (1.4, 0.0, 3.53319349891788e-1), (3.0, 4.0, 6.98048046479978e-2),
                          (10.0, 8.0, 3.44594443948831e-2))
            @test S.smear(v, Float32(a)) ≈ h rtol = 1e-8
        end
        @test S.smear(1.0, 0.0) ≈ exp(-1.0) && S.smear(30.0, 0.0) == 0.0 && S.smear(-2.0, 0.1f0) == S.smear(2.0, 0.1f0)
        # it is the Voigt function, to the accuracy of the approximation: 1e-2 for the damping of the weak lines
        @test all(isapprox(S.smear(v, a), S.convolve(v, a); rtol = 1e-2) for a in (0.01, 0.1, 0.5), v in (0.0, 1.0, 2.5, 6.0))
    end

    spec, kw = read(joinpath(REF, "iron", "toyfe.5"), Spec)
    @test kw.sampling === :opacity && kw.Δνsample == 10.0
    atoms = assemble(spec; dir = REF, kw...)
    data = atoms.iron[4]
    @test sprint(show, data) == "IronData(8 even and 6 odd levels, 50 lines, 2 + 2 superlevels)"
    # without opacity sampling the files are not read, nor with the lines in detailed balance
    @test isempty(assemble(spec; dir = REF, kw..., sampling = nothing).iron)
    @test isempty(assemble(S.balance(spec); dir = REF, kw...).iron)
    @test_throws ArgumentError assemble(spec; dir = REF, kw..., data = (path, n) -> begin
        a = read(path, AtomicData; nlevels = n, ispodf = :opacity)
        AtomicData{Int,Float64}(a.levels, a.continuum, a.lines, nothing, a.trailer)
    end)

    @testset "superlevels" begin
        s = S.assign(data, false)
        @test s.even == [1, 1, 1, 1, 2, 2, 2, 2] && s.odd == [1, 1, 1, 2, 2, 2]
        @test s.weight == ([24.0, 22.0], [15.0, 21.0])                    # the sums of the statistical weights
        @test s.energy[1] ≈ [(7 * 1300 + 3 * 5200 + 9 * 11800) / 24, (5 * 21000 + 7 * 26500 + 6 * 33800 + 4 * 44200) / 22]
        @test s.order == [1, 2, 3, 4]                                      # by increasing energy: the levels of the ion
        # the calculated levels (a negative energy) are left out of the superlevels if only observed ones count
        o = S.assign(data, true)
        @test o.even[5] == 0 && o.odd[4] == 0 && o.weight == ([24.0, 17.0], [15.0, 14.0])
        # the occupation probabilities of TLUSTY at three depths of the model
        T = read(joinpath(REF, "iron", "toyiron.7"), Model).temp
        w = S.weigh(s, data, T)
        theirs = [0.870677850795391 0.887462445868603 0.995689216529438
                  0.767498532771120 0.793220001819822 0.990120676017395
                  0.763316533321986 0.786861954468340 0.987721683149594
                  0.501722510506479 0.527762095600866 0.942405771326721]
        @test w[:, [1, 35, 70]] ≈ theirs rtol = 1e-12
    end

    model = read(joinpath(REF, "iron", "toyiron.7"), Model)
    abund = compose(spec; dir = REF, kw...)
    freq = sample(spec, atoms; kw...)
    @test freq.treatment.νstart == 1.2e16 && freq.treatment.νcoarse ≈ 3.28805e15 / 9 && freq.continuum == 42
    @test freq.treatment.Δ ≈ 1.51806251139295e-2 rtol = 1e-14
    iron = S.blanket(spec, atoms, model, freq; kw...)

    @testset "the lines and their cross-sections" begin
        @test iron.lines == Dict(4 => 41)                       # of the 50 lines, 3 are weak and 2 out of the window of frequencies
        @test iron.depths == [1, 49, 70] && iron.index[[1, 2, 49, 50, 70]] == [1, 1, 1, 2, 2]
        @test iron.weight[1] == 1.0 && iron.weight[49] == 0.0 && iron.weight[70] == 0.0 && all(0 .<= iron.weight .<= 1)
        @test sum(size.(iron.σ, 2)) == 15461 == sum(length, iron.range) && all(σ -> size(σ, 1) == 3, iron.σ)
        # the four transitions between a level of each parity, and the first and last of their points in TLUSTY
        n = atoms.ions[4].nfirst - 1
        @test [(atoms.transitions[k].lower - n, atoms.transitions[k].upper - n) for k in iron.transitions] ==
              [(1, 3), (1, 4), (2, 3), (2, 4)]
        @test iron.range == [10186:13194, 4886:7971, 11759:16892, 5700:9931]
        for (j, first, last) in ((1, [-46.017467, -44.848991, -40.461403], [-51.343594, -50.235779, -45.872162]),
                                 (2, [-50.874821, -49.726994, -45.346233], [-52.849213, -51.669865, -47.276981]),
                                 (3, [-48.125885, -47.155354, -42.871067], [-41.214127, -40.222439, -35.925350]),
                                 (4, [-49.901390, -48.858292, -44.531715], [-43.143017, -42.123322, -37.810638]))
            @test iron.σ[j][:, 1] ≈ first atol = 1e-5                # TLUSTY keeps the logarithm in single precision
            @test iron.σ[j][:, end] ≈ last atol = 1e-5
        end
        # the lines of pairs of levels of one parity, and those that no transition of the model has, bring no cross-section
        @test isempty(setdiff(iron.transitions, findall(S.isiron, atoms.transitions)))
        @test all(k -> iron.oscillator[k] > 0, iron.transitions)
        @test_throws ArgumentError S.blanket(spec, atoms, model, freq; kw..., jids = 5)
        # the cross-section at a depth between those of the three: the logarithm interpolated in the column mass
        φ = S.shape(iron, 1, length(model.dm))
        @test φ[1, 1] ≈ exp(iron.σ[1][1, 1]) && φ[1, 70] ≈ exp(iron.σ[1][3, 1])
        id = 30
        a = (log(model.dm[49]) - log(model.dm[id])) / (log(model.dm[49]) - log(model.dm[1]))
        @test φ[1, id] ≈ exp(a * iron.σ[1][1, 1] + (1 - a) * iron.σ[1][2, 1])
        # the profiles of the lines of the model take these
        p = tabulate(spec, atoms, abund, model, freq; kw..., iron)
        j = findfirst(==(iron.transitions[1]), p.transitions)
        ij = 11000
        @test p.σ[S.locate(p, ij, j), :] ≈ φ[ij-first(iron.range[1])+1, :] rtol = 1e-14
        # without the cross-sections the table makes them for its model
        @test tabulate(spec, atoms, abund, model, freq; kw...).σ == p.σ
    end

    @testset "the Corrected behaviour keeps double precision" begin
        corrected = behaviour(Corrected()) do
            constants(() -> S.blanket(spec, atoms, model, freq; kw...), Constants())
        end
        @test eltype(first(corrected.σ)) == Float64 && abs(corrected.lines[4] - iron.lines[4]) <= 2 && length(corrected.σ) == 4
    end

    @testset "an LTE model with the iron lines against TLUSTY" begin
        # the model of the LTE-grey chain, with the iron lines sampled on top: 23 iterations, the cross-sections made
        # again after the 7th, 11th and 15th, with the profiles that the starting model gives to the other lines
        c = converge(Feautrier(), spec, atoms, abund, model, freq; kw...)
        theirs = read(joinpath(REF, "iron", "toyfe.7"), Model)
        @test c.converged && length(c.history) == 23
        changes = [5.85, 1.48, 0.793, 0.407, 0.289, 0.205, 0.0746, 0.0465, 0.028, 0.018, 0.0354, 0.0208, 0.0105, 0.00686, 0.0371,
                   0.0195, 0.00951, 0.00608, 0.00384, 0.00298, 0.0023, 0.00177, 0.000337]
        @test all(isapprox.([h.change for h in c.history], changes; rtol = 1e-2))
        for field in (:dm, :temp, :elec, :dens)
            @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
        end
    end
end

@testset "Iron superlevels out of LTE" begin
    # The made-up Fe III of the iron lines again, out of LTE from its LTE model: TLUSTY takes 27 iterations, with the
    # cross-sections made again after the 7th, 11th and 15th.
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "iron", "toyfen.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    abund = compose(spec; dir = REF, kw...)
    freq = sample(spec, atoms; kw...)
    model = read(joinpath(REF, "iron", "toyfe.7"), Model)
    iron = S.blanket(spec, atoms, model, freq; kw...)
    ion = atoms.ions[findfirst(i -> i.atom == 26, atoms.ions)]
    n = ion.nfirst - 1
    pair(i, j) = findfirst(t -> t.lower == n + i && t.upper == n + j, atoms.transitions)

    @testset "collision strengths" begin
        # OMECOL of TLUSTY for the pairs of the four superlevels, from the strengths of all pairs of levels and of the lines
        theirs = ((1, 2) => 3.73470956098216e-10, (1, 3) => 2.54927110390054e-8, (1, 4) => 1.94930102447058e-14,
                  (2, 3) => 3.56817233876765e-10, (2, 4) => 2.30648080109623e-13, (3, 4) => 1.19131075102221e-11)
        for ((i, j), ω) in theirs
            @test iron.omega[pair(i, j)] ≈ ω rtol = 1e-12
        end
        @test iron.teff == emit(spec.object) && all(t -> atoms.transitions[t].collision == 9, keys(iron.omega))
        # where an odd superlevel lies below an even one the lines are left out, as in TLUSTY, unless corrected
        A = [0.0 1.0 2.0; 1.0 0.0 3.0; 4.0 5.0 0.0]
        @test S.reflect(Tlusty208(), A, 3, 1) == 4.0 && S.reflect(Corrected(), A, 3, 1) == 2.0
        @test S.reflect(Tlusty208(), A, 1, 3) == S.reflect(Corrected(), A, 1, 3) == 2.0
    end

    @testset "rates and weights at a depth" begin
        id = 20
        T, ne = model.temp[id], model.elec[id]
        wop, wnhint = S.weigh(atoms, ne, T; iron, depth = id)
        @test wop[ion.nfirst:ion.nlast] == iron.wop[findfirst(i -> i.atom == 26, atoms.ions)][:, id]
        @test all(wop[ion.nfirst:ion.nlast] .< 1) && all(==(1), S.weigh(atoms, ne, T)[1][ion.nfirst:ion.nlast])
        # code 9 takes the strength at Teff to T
        q = S.collide(atoms, ne, T; wnhint, iron)
        for (i, j) in ((1, 3), (2, 4), (3, 4))
            k = pair(i, j)
            u = atoms.transitions[k].ν * constants().HK / T
            @test q.up[k] ≈ ne * iron.omega[k] * sqrt(iron.teff / T) * exp(-u * (1 - T / iron.teff)) rtol = 1e-12
        end
        @test_throws ArgumentError S.collide(atoms, ne, T; wnhint)               # without the strengths it has none
    end

    @testset "the iterations" begin
        c = converge(Feautrier(), spec, atoms, abund, model, freq; kw...)
        theirs = read(joinpath(REF, "iron", "toyfen.7"), Model)
        changes = [3.25, 0.505, 0.486, 0.136, 0.996, 0.953, 1.35, 0.438, 0.415, 0.267, 2.01, 0.755, 0.377, 0.273, 2.27,
                   0.838, 0.404, 0.292, 0.0864, 0.0354, 0.0404, 0.038, 0.00492, 0.00366, 0.00287, 0.00228, 0.000943]
        @test c.converged && length(c.history) == 27
        @test all(isapprox.([h.change for h in c.history], changes; rtol = 1e-2))
        for field in (:dm, :temp, :elec, :dens)
            @test all(isapprox.(getfield(c.model, field), getfield(theirs, field); rtol = 3e-6))
        end
        big = theirs.popul .> 1e-10 .* maximum(theirs.popul; dims = 1)
        @test all(isapprox.(c.model.popul[big], theirs.popul[big]; rtol = 1e-5))
    end
end

@testset "Microturbulence" begin
    S = StellarAtmospheres
    # in km/s below 1000, else in cm/s; a negative velocity broadens the lines and exerts no pressure
    @test S.stir(2.0) == S.stir(-2.0) == S.stir(2e5) == 2e5
    @test S.stir(2.0, true) == 2e5 && S.stir(-2.0, true) == S.stir(2.0, false) == 0

    theirs(name; kw...) = read(joinpath(REF, "turb", name), Model; kw...)
    agrees(m, t) = all(all(isapprox.(getfield(m, f), getfield(t, f); rtol = 1e-5)) for f in (:temp, :elec, :dens)) &&
                   all(isapprox.(m.popul, t.popul; rtol = 2e-4, atol = 1e-10))

    @testset "a star against TLUSTY" begin
        spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
        c = converge(Feautrier(), spec; dir = REF, kw..., ξ = 10.0)
        @test c.converged && length.((c.start.start.history, c.start.history, c.history)) == (11, 20, 29)
        @test agrees(c.start.start.model, theirs("hhe35lt.7"))
        @test agrees(c.model, theirs("hhe35nl.7"))
    end
    @testset "a disk against TLUSTY" begin
        spec, kw = read(joinpath(REF, "disk", "d1nl.5"), Spec)
        c = converge(Feautrier(), spec; dir = REF, kw..., ξ = 2.0)
        @test c.converged && length.((c.start.start.history, c.start.history, c.history)) == (10, 10, 13)
        @test agrees(c.model, theirs("d1nl.7"; disk = true))
    end
    @testset "the convective grey model against TLUSTY" begin
        spec, kw = read(joinpath(REF, "hhe", "hhe115conv.5"), Spec)
        atoms, abund = assemble(spec; dir = REF, kw...), compose(spec; dir = REF, kw...)
        start(; extra...) = solve(spec, atoms, abund, sample(spec, atoms; kw...); kw..., extra...)
        calm, m, t = start(), start(ξ = 8.0), theirs("conv.7")
        # TLUSTY's flux in some layers is round-off (below), so its own model is only good to a few 1e-4
        @test m.dm ≈ t.dm rtol = 5e-4
        @test m.temp ≈ t.temp rtol = 5e-4
        @test m.dens ≈ t.dens rtol = 5e-4
        @test maximum(abs.(m.dens ./ calm.dens .- 1)) > 0.05
    end
    @testset "round-off of the convective gradient" begin
        @test S.exceed(Corrected(), 0.3, 0.02) ≈ S.exceed(Tlusty208(), 0.3, 0.02) rtol = 1e-12
        @test S.exceed(Corrected(), 1e8, 0.02) ≈ 4e-20 rtol = 1e-12
        @test S.exceed(Tlusty208(), 1e8, 0.02) == 0
    end
end

# linearize takes ξ for the hydrostatic equilibrium and must give it to the line profiles that it makes, too
@testset "Microturbulent profiles of the linearization" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw..., ξ = 10.0)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)
    profiles = StellarAtmospheres.tabulate(spec, a, abund, model, freq; kw..., ξ = 10.0)
    made = linearize(Feautrier(), spec, a, abund, model, freq; kw..., ξ = 10.0)
    given = linearize(Feautrier(), spec, a, abund, model, freq; kw..., ξ = 10.0, profiles)
    @test made.rhs == given.rhs && made.matrix.B == given.matrix.B
    still = StellarAtmospheres.tabulate(spec, a, abund, model, freq; kw...)          # without microturbulence
    @test linearize(Feautrier(), spec, a, abund, model, freq; kw..., ξ = 10.0, profiles = still).rhs != made.rhs
end

# A line whose populations are inverted: by default it neither absorbs nor amplifies, but still emits
@testset "Inverted lines" begin
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)
    profiles = S.tabulate(spec, a, abund, model, freq; kw...)
    table = S.tabulate(a, freq)
    id = 30
    # the strongest line at a point where it acts alone, with ten times more atoms per state above than below
    alone = [ij for ij in eachindex(freq.ν) if profiles.start[ij+1] - profiles.start[ij] == 1]
    ij = alone[argmax([profiles.σ[profiles.start[ij], id] for ij in alone])]
    tr = a.transitions[profiles.transitions[profiles.line[profiles.start[ij]]]]
    pop = model.popul[:, id]
    pop[tr.upper] = 10 * pop[tr.lower] * a.levels[tr.upper].g / a.levels[tr.lower].g
    T, ne = model.temp[id], model.elec[id]
    wop, wn = S.weigh(a, ne, T)
    sbf, _, g = S.balance(a, ne, T, wn)
    opacity(p, lines) = (c = S.condense(a, table, T, ne, p, wop, wn, g, sbf; lines);
                         x = S.Continuum(length(freq.ν)); S.sweep!(x, nothing, a, table, c, 1:length(freq.ν)); x)
    slope(p) = (c = S.condense(a, table, T, ne, p, wop, wn, g, sbf; lines = view(profiles, id));
                χ = zeros(S.FIXED_ROWS + length(a.levels), 1); η = zero(χ);
                S.sweep!(S.Continuum(1), S.Tally(T, ne, p, χ, η), a, table, c, ij:ij); (χ, η))
    behaviour(DEFAULT_BEHAVIOUR) do                             # the tests otherwise run as TLUSTY
        bare, mine = opacity(pop, nothing), opacity(pop, view(profiles, id))
        theirs = behaviour(() -> opacity(pop, view(profiles, id)), Tlusty208())
        @test theirs.abso[ij] < bare.abso[ij]                       # TLUSTY counts the negative absorption
        @test mine.abso[ij] ≈ bare.abso[ij] rtol = 1e-9             # here the line adds none
        @test mine.emis[ij] == theirs.emis[ij] > bare.emis[ij]
        # the derivatives are those of this opacity, by the populations of both levels. The line is some thousand times
        # the continuum, which leaves its round-off where its absorption and stimulated emission cancel
        χ, η = slope(pop)
        for n in (tr.lower, tr.upper)
            h = 0.1 * pop[n]                                          # the dependence is linear
            more, less = copy(pop), copy(pop)
            more[n] += h
            less[n] -= h
            up, down = opacity(more, view(profiles, id)), opacity(less, view(profiles, id))
            @test χ[S.FIXED_ROWS+n, 1] ≈ (up.abso[ij] - down.abso[ij]) / 2h rtol = 1e-4 atol = 1e-12 * abs(theirs.abso[ij]) / pop[n]
            @test η[S.FIXED_ROWS+n, 1] ≈ (up.emis[ij] - down.emis[ij]) / 2h rtol = 1e-4
        end
    end
end

# The opacity and emissivity of the continua and lines at one depth as a function of x = [T; ne; populations], for
# ForwardDiff to differentiate. What the hand-written derivatives neglect, as OPACFD does, is held fixed: the occupation
# probabilities, the line profiles and the statistical weights of the merged levels come in as numbers, and the methods
# below keep the dissolved fractions, the Gaunt factors and the cross-sections of the merged levels from varying. The
# Rayleigh scattering, whose derivatives are left out too, is switched off.
struct Frozen{G<:NamedTuple}
    given::G
end

function (f::Frozen)(x)
    (; atoms, table, wop, wnhint, weights, lines) = f.given
    T, ne, pop = x[1], x[2], x[3:end]
    sbf, _, g = StellarAtmospheres.balance(atoms, ne, T, wnhint)
    # the Saha-Boltzmann factor of a merged level goes with its weight, which stays
    c = absorb(atoms, table, T, ne, pop, wop, wnhint, weights, sbf .* weights ./ g; irsct = false, lines)
    [c.abso; c.emis]
end

const Partial = ForwardDiff.Dual{<:ForwardDiff.Tag{<:Frozen}}

StellarAtmospheres.dissolve(ν::Real, ν0::Real, z::Integer, ne::Partial, T::Partial; bergfc::Real = 1.0,
                            correlation::Real = 0.09) =
    StellarAtmospheres.dissolve(ν, ν0, z, ForwardDiff.value(ne), ForwardDiff.value(T); bergfc, correlation)
StellarAtmospheres.fit(T::Partial) = StellarAtmospheres.fit(ForwardDiff.value(T))
Base.merge(atoms::StellarAtmospheres.Atoms, T::Partial, wnhint::AbstractVector, g::AbstractVector) =
    merge(atoms, ForwardDiff.value(T), wnhint, g)

@testset "Derivatives against automatic differentiation" begin
    S = StellarAtmospheres
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nc.7"), Model)
    profiles = S.tabulate(spec, a, abund, model, freq; kw...)
    table = S.tabulate(a, freq)
    nf, nl = length(freq.ν), length(a.levels)

    # the two sets of derivatives at the depth `id` with the populations `pop`, by all of T, ne and the populations
    function compare(id, pop)
        T, ne = model.temp[id], model.elec[id]
        wop, wn = S.weigh(a, ne, T)
        sbf, _, g = S.balance(a, ne, T, wn)
        lines = view(profiles, id)
        c, grad = differentiate(a, table, T, ne, pop, wop, wn, g, sbf; levels = collect(1:nl),
                                scattering = Corrected(), irsct = false, lines)
        x = [T; ne; pop]
        J = ForwardDiff.jacobian(Frozen((; atoms = a, table, wop, wnhint = wn, weights = g, lines)), x)
        # their differences, as fractions of the quantity over the variable
        for (hand, auto, value) in ((grad.χ, J[1:nf, :], c.abso), (grad.η, J[nf+1:end, :], c.emis))
            @test maximum(abs.(permutedims(hand) .- auto) .* x' ./ abs.(value)) < 1e-7
        end
        c
    end

    for id in (1, 20, 35, 50, length(model.dm))
        compare(id, model.popul[:, id])
    end

    # an inverted line, which by default neither absorbs nor amplifies
    id = 30
    tr = a.transitions[first(profiles.transitions)]
    pop = model.popul[:, id]
    pop[tr.upper] = 10 * pop[tr.lower] * a.levels[tr.upper].g / a.levels[tr.lower].g
    quenched = behaviour(() -> compare(id, pop), Corrected())
    @test quenched.abso != compare(id, pop).abso                # as TLUSTY, the line amplifies

    # the partition functions, Irwin's and the standard ones
    irwin = read(joinpath(REF, "data", "irwin_bc.dat"), S.IrwinTable)
    for (atom, stage, T) in ((2, 1, 9000.0), (8, 2, 14646.0), (26, 2, 6000.0), (26, 3, 2.0e4))
        # the last bound level goes as (T / ne)^(1/4), which the derivative of the standard functions includes
        u(t; kw...) = partition(atom, stage, t, 1e14, 30.0 * sqrt(sqrt(t / T)); irwin = true, table = irwin, kw...)
        auto = ForwardDiff.derivative(t -> u(t)[1], T)
        @test behaviour(() -> u(T)[2], Corrected()) ≈ auto rtol = 1e-10
        @test u(T)[2] == (stage <= 2 && T < 16000 ? 0 : u(T; irwin = false)[2])     # TLUSTY's is zero
    end
end

@testset "Behaviour" begin
    S = StellarAtmospheres
    corrected(g) = behaviour(g, Corrected())
    @testset "setting" begin
        @test DEFAULT_BEHAVIOUR == Corrected() && behaviour() == Tlusty208()
        @test corrected(behaviour) == Corrected() && behaviour() == Tlusty208()           # a scoped change is undone
        @test_throws ErrorException behaviour(() -> error("fails"), Corrected())
        @test behaviour() == Tlusty208()
        @test constants(behaviour, Constants()) == Tlusty208()                           # independent of the constants
        @test S.store(Tlusty208(), 1 / 3) == Float64(1.0f0 / 3) && S.store(Corrected(), 1 / 3) === 1 / 3
    end
    @testset "Sc II" begin
        @test S.select(Tlusty208(), 21, 2) === S.PARTITIONS[20].stages[3]
        @test S.select(Corrected(), 21, 2) === S.PARTITIONS[21].stages[2] && S.PARTITIONS[21].stages[2].g₀ == 3
        @test corrected(() -> partition(21, 2, 3000.0, 1e14, 50.0)[1]) > 3 > partition(21, 2, 3000.0, 1e14, 50.0)[1]
    end
    @testset "convective derivatives" begin
        cc = compose(read(joinpath(REF, "hhe", "hhe115conv.5"), Spec).spec; dir = REF)
        ∇(difp) = differentiate(cc, 52, 12000.0, 5e3, 1e-3; difp).grdadb
        @test corrected(() -> ∇(0.01)) ≈ ∇(0.01) rtol = 1e-5       # for difp = dift, but for how far ne is iterated
        @test corrected(() -> ∇(0.03)) ≈ ∇(0.01) rtol = 1e-3
        @test !isapprox(∇(0.03), ∇(0.01); rtol = 0.1)                                  # TLUSTY's quotient is off
    end
    @testset "cross-section of a continuum without a threshold" begin
        # He II with the last of its 14 levels made a merged level, which has no threshold of its own
        mktempdir() do dir
            cp(joinpath(REF, "data"), joinpath(dir, "data"))
            file = joinpath(dir, "data", "he2.dat")
            chmod(file, 0o644)
            write(file, replace(read(file, String), "' (N=14) '  1 0." => "' (N=14) ' -1 0."))
            spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
            below_merged(a) = (m = only(i for (i, l) in enumerate(a.levels) if l.mode isa MergedLevel && l.atom == 2);
                               [t.σ₀ for t in a.transitions if !isline(t) && t.lower in (m - 1, m)])
            old, new = below_merged(assemble(spec; dir)), corrected(() -> below_merged(assemble(spec; dir)))
            @test old[1] == new[1] > 0
            @test new[2] == new[1] && old[2] == 2 * old[1]
        end
    end
    @testset "hydrogen pseudo-continuum" begin
        a = assemble(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec; dir = REF)
        t = a.transitions[3]                                       # the continuum of H I n = 3, with an edge below it
        @test (t.lower, abs(t.mode)) == (3, 5) && 0 < t.νcut < t.ν
        ν = 1.1 * t.νcut                                           # where the decay of TLUSTY is under way
        @test absorb(a, 3, ν, 1) / corrected(() -> absorb(a, 3, ν, 1)) ≈ (ν - t.νcut) / (min(1.25t.νcut, t.ν) - t.νcut)
    end
    @testset "Simpson weights" begin
        spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec).spec
        a = assemble(spec; dir = REF)
        old, new = sample(spec, a), corrected(() -> sample(spec, a))
        @test old.ν == new.ν && old.w != new.w
        @test old.w ≈ new.w rtol = 1e-7
    end
end

@testset "Rybicki scheme" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    start = solve(spec, a, abund, freq; kw...)
    theirs = read(joinpath(REF, "hhe", "hhe35ltr.7"), Model)        # TLUSTY's model of ifryb = 1
    agree(m, rtol) = all(all(isapprox.(getfield(m, f), getfield(theirs, f); rtol)) for f in (:temp, :elec, :dens))

    @testset "matrices of the first iteration" begin
        # the radiative equilibrium rows of TLUSTY's first iteration (after RYBENE) at depths 1, 35 and 69
        table = StellarAtmospheres.tabulate(a, freq)
        sources = StellarAtmospheres.choose(spec; bergfc = 1.0, ifmoff = false, hminus = true, heminus = true, rayleighH = true,
                                            rayleighHe = true, h2plus = true)
        angles = Angles(3)
        boundary = StellarAtmospheres.bound(spec.object; kw...)
        χ, η, σ, rad = StellarAtmospheres.observe(a, table, start, angles, boundary; bergfc = 1.0, sources...)
        grd = StellarAtmospheres.accelerate(freq, χ, rad, start)        # GRD of RYBHEQ, which OPACTR uses too
        model = StellarAtmospheres.support(a, abund, start, grd, StellarAtmospheres.weigh(spec.object))
        χ, η, σ, rad = StellarAtmospheres.observe(a, table, model, angles, boundary; bergfc = 1.0, sources...)
        slope = StellarAtmospheres.differentiate(a, abund, table, model, grd, StellarAtmospheres.weigh(spec.object);
                                                 sources...)
        nd = length(model.dm)
        κ = [first(StellarAtmospheres.average(freq.ν, freq.w, StellarAtmospheres.Continuum(χ[:, id], η[:, id], σ[:, id]),
                                              model.temp[id])) / model.dens[id] for id in 1:nd]
        τ = zeros(nd)
        τ[1] = κ[1] * model.dm[1] / 2
        for id in 2:nd
            τ[id] = τ[id-1] + (model.dm[id] - model.dm[id-1]) / 2 * (κ[id] + κ[id-1])
        end
        reint, redif = StellarAtmospheres.divide(τ, 0.5, 0)
        @test all(==(1), reint) && findfirst(>(0), redif) == 49
        wm, wr, vau, val = StellarAtmospheres.eliminate(freq, model, slope, rad, reint, redif, angles, StellarAtmospheres.Semiinfinite())
        @test size(wm) == (nd, nd) && all(isfinite, wm) && all(isfinite, wr)
        @test wm[1, 1] ≈ -2.3633979e-11 rtol = 1e-4
        @test wm[69, 69] ≈ 8.2105555e7 rtol = 1e-4
        # the differential form of the equilibrium at every depth, the surface included
        wm2, wr2, = StellarAtmospheres.eliminate(freq, model, slope, rad, zeros(nd), ones(nd), angles, StellarAtmospheres.Semiinfinite())
        @test all(isfinite, wm2) && all(isfinite, wr2) && wr2[1] != 0
        flux = constants().SIG4P * spec.object.teff^4
        @test [wr[1], wr[35], wr[69]] .+ flux .* redif[[1, 35, 69]] ≈
              [2.1648206e-8, 20.203988, 2.2117242e11] rtol = 1e-4
    end

    @testset "against TLUSTY" begin
        c = converge(Rybicki(), spec, a, abund, start, freq; kw..., Δmax = 1e-5)
        @test c.converged && 8 <= length(c.history) <= 20
        @test findall(h -> h.extrapolated, c.history) == filter(<=(length(c.history)), [7, 11, 15, 19])
        @test agree(c.model, 1e-3)
        # the populations of the levels that are negligible at a depth are not compared
        floor = 1e-6 .* maximum(theirs.popul; dims = 1)
        @test all(isapprox.(c.model.popul, theirs.popul; rtol = 5e-2, atol = 0) .| (abs.(c.model.popul .- theirs.popul) .< floor))
        @test c.radiation.J == solve(Feautrier(), spec, a, c.model, freq; kw...).J
    end

    @testset "corrected behaviour" begin
        c = behaviour(() -> converge(Rybicki(), spec, a, abund, start, freq; kw..., Δmax = 1e-5), Corrected())
        @test c.converged && length(c.history) <= 20
        @test agree(c.model, 1e-3)
        # the iterations do not depend on the size of the displacement of the derivatives, as the rows are scaled
        for δ in (0.0099, 0.0102)
            d = behaviour(() -> converge(Rybicki(), spec, a, abund, start, freq; kw..., δ), Corrected())
            @test d.converged && length(d.history) <= 10
        end
    end

    @testset "other models" begin
        nlte = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec).spec    # out of LTE every iteration needs Λ iterations
        @test_throws ArgumentError converge(Rybicki(), nlte, a, abund, start, freq; nλ = 0)
        @test_throws ArgumentError converge(Rybicki(), nlte, a, abund, start, freq; zeroiter = 0)
        @test_throws ArgumentError converge(Rybicki(), spec, a, abund, start, freq; kw..., ξ = 2.0)
    end
end

@testset "Rybicki scheme with lines" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35ll.5"), Spec)            # the H-He lines in LTE
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    start = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)              # TLUSTY's LTE model without lines
    # TLUSTY's models of ifryb = 1 with chmax = 1e-5, and with xgrad = 0.02, which leaves all the points of lines out
    # of the radiative force
    theirs = read(joinpath(REF, "hhe", "hhe35ll.7"), Model)
    screened = read(joinpath(REF, "hhe", "hhe35llx.7"), Model)
    largest(m, t, f) = maximum(abs.(getfield(m, f) ./ getfield(t, f) .- 1))
    agree(m, t, rtol) = all(largest(m, t, f) < rtol for f in (:temp, :elec, :dens))
    solveit(; options...) = converge(Rybicki(), spec, a, abund, start, freq; kw..., Δmax = 1e-5, options...)

    @testset "against TLUSTY" begin
        c = solveit()
        @test c.converged && length(c.history) <= 15
        @test agree(c.model, theirs, 3e-5)
        floor = 1e-6 .* maximum(theirs.popul; dims = 1)
        @test all(isapprox.(c.model.popul, theirs.popul; rtol = 1e-3, atol = 0) .|
                  (abs.(c.model.popul .- theirs.popul) .< floor))
        # the lines were selected from the starting model, and the radiation is that of the grid of the selection
        @test size(c.radiation.J) == (length(freq), length(start.dm))
    end

    @testset "lines left out of the radiative force" begin
        @test !agree(screened, theirs, 0.1)
        c = solveit(xgrad = 0.02)
        @test c.converged && length(c.history) <= 15
        @test agree(c.model, screened, 3e-5)
    end

    @testset "corrected behaviour" begin
        # it keeps the merged superlines of hydrogen and computes the profiles of each model
        c = behaviour(() -> solveit(), Corrected())
        @test c.converged && length(c.history) <= 25
        @test agree(c.model, theirs, 1e-2)
    end
end

# data/tremblay.dat has the tables of the lines 1-2, 1-3 and 2-3 of TLUSTY's file. dwarf is a white dwarf of 20000 K,
# log g = 8, of hydrogen with three levels: grey.7 is TLUSTY's grey model, dwarf.7 its converged one with IFRYB = 1 and
# profiles.txt the cross-sections of an instrumented run at chosen temperatures and densities
@testset "Rybicki scheme out of LTE" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nc.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    freq, abund = sample(spec, a; kw...), compose(spec; dir = REF, kw...)
    start = read(joinpath(REF, "hhe", "hhe35lt.7"), Model)
    # TLUSTY's model without iterations (ifryb = 1): the populations of its last hydrostatic step
    m = converge(Rybicki(), spec, a, abund, start, freq; kw..., niter = 0).model
    t = read(joinpath(REF, "hhe", "hhe35ry0.7"), Model)
    @test all(maximum(abs.(getfield(m, f) ./ getfield(t, f) .- 1)) < 1e-5 for f in (:temp, :elec, :dens))
    @test all(isapprox(x, y; rtol = 2e-5) for (x, y) in zip(m.popul, t.popul) if y > 1e-10)
end

@testset "Unsöld-Lucy temperature correction" begin
    S = StellarAtmospheres
    function load(name)
        spec, kw = read(joinpath(REF, "hhe", name), Spec)
        a = assemble(spec; dir = REF, kw...)
        spec, a, compose(spec; dir = REF, kw...), sample(spec, a; kw...), kw
    end
    model(name) = read(joinpath(REF, "hhe", name), Model)
    largest(m, t, f) = maximum(abs.(getfield(m, f) ./ getfield(t, f) .- 1))
    structure(m, t, rtol) = all(largest(m, t, f) < rtol for f in (:temp, :elec, :dens))
    function agree(m, t)
        @test structure(m, t, 1e-6)
        @test all(isapprox(x, y; rtol = 1e-4) for (x, y) in zip(m.popul, t.popul) if y > 1e-10)
    end

    # TLUSTY's models of itlucy > 0, which its slips take far from radiative equilibrium: in LTE from the grey model,
    # with 12 corrections and their extrapolations; out of LTE after one iteration, with lines, and in the Rybicki
    # scheme (ifryb = 1)
    spec, a, abund, freq, kw = load("hhe35lt.5")
    agree(converge(Feautrier(), spec, a, abund, freq; kw..., niter = 0, nlucy = 12).model, model("hhe35ltu.7"))
    spec, a, abund, freq, kw = load("hhe35nc.5")
    start = model("hhe35lt.7")
    agree(converge(Feautrier(), spec, a, abund, start, freq; kw..., niter = 1, nlucy = 1).model, model("hhe35ncu.7"))
    ry, t = converge(Rybicki(), spec, a, abund, start, freq; kw..., niter = 0, nlucy = 1).model, model("hhe35ryu.7")
    @test structure(ry, t, 2e-5)
    # the levels below 1e-8 lie at the limit under which populations are set to zero (`popzero`)
    @test all(isapprox(x, y; rtol = 1e-4) for (x, y) in zip(ry.popul, t.popul) if y > 1e-8)
    spec, a, abund, freq, kw = load("hhe35nl.5")
    agree(converge(Feautrier(), spec, a, abund, model("hhe35nc.7"), freq; kw..., niter = 0, nlucy = 1).model,
          model("hhe35nlu.7"))

    @testset "corrected behaviour" begin
        spec, a, abund, freq, kw = load("hhe35lt.5")
        solveit(n) = behaviour(() -> converge(Feautrier(), spec, a, abund, freq; kw..., nlucy = n), Corrected())
        plain, helped = solveit(0), solveit(2)
        @test plain.converged && helped.converged && length(helped.history) < length(plain.history)
        @test largest(helped.model, plain.model, :temp) < 1e-4
        @test helped.history[1].temperature < plain.history[1].temperature / 4

        spec, a, abund, freq, kw = load("hhe35ll.5")                   # LTE with lines in the Rybicki scheme
        start = model("hhe35lt.7")
        scheme(n) = behaviour(() -> converge(Rybicki(), spec, a, abund, start, freq; kw..., nlucy = n), Corrected())
        plain, helped = scheme(0), scheme(1)
        @test plain.converged && helped.converged && largest(helped.model, plain.model, :temp) < 1e-2
    end

    @testset "when the corrections stop" begin
        stop(b, i, change; ngstart = 7) = S.retain(b, 2, i, change; ngstart, Δmaxtemp = 0.01)
        @test stop(Corrected(), 1, 0.5) == 2 && stop(Corrected(), 1, 0.001) == 0
        @test stop(Corrected(), 6, 0.5) == 0 && stop(Corrected(), 6, 0.5; ngstart = 0) == 2
        @test stop(Tlusty208(), 20, 0.001) == 2
    end

    @testset "what it does not take" begin
        spec, a, abund, freq, kw = load("hhe35lt.5")
        start = model("hhe35lt.7")
        iterate(; options...) = converge(Feautrier(), spec, a, abund, start, freq; kw..., niter = 0, options...)
        @test_throws ArgumentError iterate(nlucy = -1)
        @test_throws ArgumentError converge(Rybicki(), spec, a, abund, start, freq; kw..., nlucy = -1)
        @test_throws ArgumentError iterate(nlucy = 1, fixmodel = true)
        @test_throws ArgumentError iterate(nlucy = 1, hydrocorr = true)
        @test_throws ArgumentError iterate(nlucy = 1, ngtemp = 3)
    end
end

@testset "Unsöld-Lucy correction with iron lines" begin
    spec, kw = read(joinpath(REF, "iron", "toyfe.5"), Spec)
    a = assemble(spec; dir = REF, kw...)
    abund, freq = compose(spec; dir = REF, kw...), sample(spec, a; kw...)
    solveit(n) = behaviour(() -> converge(Feautrier(), spec, a, abund, freq; kw..., niter = 30, nlucy = n), Corrected())
    @test !solveit(0).converged            # the model diverges from the grey one
    @test solveit(2).converged
end

@testset "Tabulated hydrogen profiles" begin
    dir = joinpath(REF, "dwarf")
    tables = read(joinpath(REF, "data", "tremblay.dat"), StarkTable)
    spec, kw = read(joinpath(dir, "dwarf.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    freq = sample(spec, atoms; kw...)
    abund = compose(spec; dir = REF, kw...)
    start = read(joinpath(dir, "grey.7"), Model)
    theirs = read(joinpath(dir, "dwarf.7"), Model)
    quantum(a, t) = (a.levels[t.lower].n, a.levels[t.upper].n)
    hα = only(t for t in atoms.transitions if StellarAtmospheres.isline(t) && quantum(atoms, t) == (2, 3))
    line = (; ν₀ = hα.ν, f = hα.f, n = 2, m = 3, z = 1)
    gas(T, ne) = (; ne, T, ξ = 0.0, crossover = Ref(0.0))
    largest(m, f) = maximum(abs.(getfield(m, f) ./ getfield(theirs, f) .- 1))

    @testset "tables" begin
        @test sort(collect(keys(tables))) == [(1, 2), (1, 3), (2, 3)]
        t = tables[(2, 3)]
        @test size(t.P) == (length(t.Δλ), length(t.T), length(t.ne))
        @test hα.profile isa Tremblay && hα.profile.table.P == t.P
        @test repr(t) == "StarkTable($(length(t.Δλ)) wavelengths, 7 temperatures, 17 densities)"
    end

    @testset "cross-sections against TLUSTY" begin
        rows = [split(l) for l in eachline(joinpath(dir, "profiles.txt")) if !startswith(l, "#")]
        blocks, k, worst = 0, 1, 0.0
        while k <= length(rows)
            n, m, _, np = parse.(Int, rows[k][1:4])
            T, ne = parse.(Float64, rows[k][5:6])
            ν = [parse(Float64, r[1]) for r in rows[k+1:k+np]]
            σ = [parse(Float64, r[2]) for r in rows[k+1:k+np]]
            t = only(t for t in atoms.transitions if StellarAtmospheres.isline(t) && quantum(atoms, t) == (n, m))
            ours = StellarAtmospheres.shape(t.profile, ν, 0.0, (; ν₀ = t.ν, f = t.f, n, m, z = 1), gas(T, ne))
            worst = max(worst, maximum(abs.(ours ./ σ .- 1)))
            blocks, k = blocks + 1, k + np + 1
        end
        @test blocks == 18 && worst < 1e-10
    end

    @testset "interpolation" begin
        t = tables[(2, 3)]
        i, a, b = 5, 3, 4
        x, y = (t.T[a] + t.T[a+1]) / 2, (t.ne[b] + t.ne[b+1]) / 2
        corners = t.P[i, a:a+1, b:b+1]
        behaviour(DEFAULT_BEHAVIOUR) do
            @test StellarAtmospheres.evaluate(behaviour(), t, i, x, y) ≈ sum(corners) / 4
        end
        # at the points of the table both give its values; between them TLUSTY's formula does not
        for b in (Corrected(), Tlusty208())
            @test StellarAtmospheres.evaluate(b, t, i, t.T[3], t.ne[4]) ≈ t.P[i, 3, 4]
        end
        @test !isapprox(StellarAtmospheres.evaluate(Tlusty208(), t, i, x, y), sum(corners) / 4; rtol = 1e-4)
        @test StellarAtmospheres.evaluate(Corrected(), t, i, t.T[1], 9.0) === nothing
        # a missing value in either column that brackets the density leaves the asymptotic formula
        for e in (b, b + 1)
            gappy = StarkTable(t.Δλ, t.T, t.ne, copy(t.P), t.K)
            gappy.P[i, a, e] = -999.0
            @test StellarAtmospheres.evaluate(Corrected(), gappy, i, x, y) === nothing
        end
    end

    @testset "far Lyman wings of TLUSTY 3.02" begin
        mktempdir() do tmp
            # a fourth level of hydrogen, with the table of the line 1-3 given to the line 1-4
            mkpath(joinpath(tmp, "data"))
            for f in ("h1.dat", "irwin_bc.dat")
                cp(joinpath(REF, "data", f), joinpath(tmp, "data", f))
            end
            file = read(joinpath(REF, "data", "tremblay.dat"), String)
            write(joinpath(tmp, "data", "tremblay.dat"), replace(file, r"(?m)^( +1 +)3( +-5\.4)" => s"\g<1>4\2"))
            cp(joinpath(dir, "dwarf.flag"), joinpath(tmp, "dwarf.flag"))
            input = read(joinpath(dir, "dwarf.5"), String)
            write(joinpath(tmp, "dwarf.5"), replace(input, "   1     0     3" => "   1     0     4"))
            four, fkw = read(joinpath(tmp, "dwarf.5"), Spec)
            levels = assemble(four; dir = tmp, fkw...)
            grid = StellarAtmospheres.sample(four, levels; fkw...)
            plain = behaviour(() -> tabulate(levels, grid), Corrected())
            winged = behaviour(() -> tabulate(levels, grid), Tlusty302())
            w = only(winged.wings)
            β = only(t for t in levels.transitions if StellarAtmospheres.isline(t) && quantum(levels, t) == (1, 4))
            @test isempty(plain.wings) && w.upper == β.upper
            @test w.f ≈ 2.899e-2 rtol = 1e-6
            @test w.λ₀ ≈ 972.537 atol = 1e-3
            @test w.low < β.ν < w.high

            T, ne = 2.0e4, 1.0e16
            # within the frequencies of the line the wing is the profile of its table, with another strength
            ν = [2.997925e18 / 990]
            own = StellarAtmospheres.shape(β.profile, ν, 0.0, (; ν₀ = β.ν, f = β.f, n = 1, m = 4, z = 1), gas(T, ne))
            σ = StellarAtmospheres.consult(Tlusty302(), w, (; T, ne))(ν[1])
            @test σ ≈ only(own) * w.f / β.f rtol = 1e-2

            wop, wn = StellarAtmospheres.weigh(levels, ne, T)
            sbf, _, g = StellarAtmospheres.balance(levels, ne, T, wn)
            pop = fill(1.0e10, length(levels.levels))
            pop[w.upper] = 1.0e2                          # few enough above that the line does not amplify
            with = behaviour(Tlusty302()) do
                absorb(levels, winged, T, ne, pop, wop, wn, g, sbf)
            end
            without = behaviour(Tlusty302()) do
                absorb(levels, StellarAtmospheres.flank(winged, empty(winged.wings)), T, ne, pop, wop, wn, g, sbf)
            end
            outside = findall(x -> !(w.low <= x <= w.high), winged.ν)
            inside = setdiff(eachindex(winged.ν), outside)
            @test !isempty(outside) && !isempty(inside) && with.abso[inside] == without.abso[inside]
            @test all(with.abso[outside] .>= without.abso[outside]) && all(with.emis[outside] .>= without.emis[outside])
            # next to the line: the populations of the line, the upper level taking some back by stimulated emission
            ij = outside[argmin(abs.(winged.ν[outside] .- w.ν₀))]
            l, u = w.lower, w.upper
            back = g[l] / g[u] * pop[u] * wop[l] * exp((w.ν₀ - winged.ν[ij]) * constants().HK / T)
            @test with.abso[ij] - without.abso[ij] ≈
                  (pop[l] * wop[u] - back) * StellarAtmospheres.consult(Tlusty302(), w, (; T, ne))(winged.ν[ij]) rtol = 1e-6
        end
    end

    @testset "lines without a table or a depth" begin
        ν = [hα.ν]
        @test_throws ArgumentError StellarAtmospheres.shape(Lemke(), ν, 0.0, line, gas(2e4, 1e16))
        @test StellarAtmospheres.shape(Lemke(), ν, 0.0, line, gas(nothing, 1e16)) == [0.0]
        # the tables of Lemke have the same layout
        mktempdir() do tmp
            mkpath(joinpath(tmp, "data"))
            for f in ("h1.dat", "irwin_bc.dat")
                cp(joinpath(REF, "data", f), joinpath(tmp, "data", f))
            end
            none = assemble(spec; dir = tmp, kw..., hydrogenprofile = :lemke)
            @test all(t -> !(t.profile isa Lemke) || t.profile.table === nothing, none.transitions)
            cp(joinpath(REF, "data", "tremblay.dat"), joinpath(tmp, "data", "lemke.dat"))
            some = assemble(spec; dir = tmp, kw..., hydrogenprofile = :lemke)
            @test count(t -> t.profile isa Lemke && t.profile.table !== nothing, some.transitions) == 3
        end
    end

    @testset "the grey model" begin
        # its Rosseland mean is over the continuum points only, with gaps where the lines are, as TLUSTY takes it
        grey = solve(spec, atoms, abund, freq; kw...)
        @test all(maximum(abs.(getfield(grey, f) ./ getfield(start, f) .- 1)) < 1e-6 for f in (:dm, :temp, :elec, :dens))
        c = behaviour(() -> solve(spec, atoms, abund, freq; kw...), DEFAULT_BEHAVIOUR)
        @test maximum(abs.(c.dm ./ start.dm .- 1)) > 0.1
    end

    @testset "white dwarf against TLUSTY" begin
        c = converge(Rybicki(), spec, atoms, abund, start, freq; kw...)
        @test c.converged && length(c.history) <= 12
        @test all(largest(c.model, f) < 3e-5 for f in (:temp, :elec, :dens))
    end

    @testset "corrected behaviour" begin
        behaviour(DEFAULT_BEHAVIOUR) do
            a = assemble(spec; dir = REF, kw...)
            c = converge(Rybicki(), spec, a, abund, start, freq; kw...)
            @test c.converged
            @test all(largest(c.model, f) < 1e-2 for f in (:temp, :elec, :dens))
        end
    end
end

@testset "Rybicki scheme with convection" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe9conv.5"), Spec)           # 9000 K, hmix0 = 1
    a = assemble(spec; dir = REF, kw...)
    freq = sample(spec, a; kw...)
    abund = compose(spec; dir = REF, kw...)
    start = solve(spec, a, abund, freq; kw...)
    theirs = read(joinpath(REF, "hhe", "hhe9convr.7"), Model)           # TLUSTY's model of ifryb = 1
    agree(m, rtol) = all(all(isapprox.(getfield(m, f), getfield(theirs, f); rtol)) for f in (:temp, :elec, :dens))

    @testset "rows of the first iteration" begin
        # the rows of TLUSTY's first iteration (after RYBENE) in the convective layers: the diagonal, the elements next to it
        # and the residual of the radiative equilibrium, and the convective flux
        table = StellarAtmospheres.tabulate(a, freq)
        sources = StellarAtmospheres.choose(spec; bergfc = 1.0, ifmoff = false, hminus = false, heminus = true, rayleighH = true,
                                            rayleighHe = true, h2plus = true)
        angles = Angles(3)
        boundary = StellarAtmospheres.bound(spec.object; kw...)
        gravity = StellarAtmospheres.weigh(spec.object)
        χ, η, σ, rad = StellarAtmospheres.observe(a, table, start, angles, boundary; bergfc = 1.0, sources...)
        ptotal = gravity .* start.dm .+ StellarAtmospheres.pressure(freq, rad)[1]
        model = StellarAtmospheres.support(a, abund, start, StellarAtmospheres.accelerate(freq, χ, rad, start), gravity)
        χ, η, σ, rad = StellarAtmospheres.observe(a, table, model, angles, boundary; bergfc = 1.0, sources...)
        slope = StellarAtmospheres.differentiate(a, abund, table, model, StellarAtmospheres.accelerate(freq, χ, rad, model),
                                                 gravity; sources...)
        nd = length(model.dm)
        κ = [first(StellarAtmospheres.average(freq.ν, freq.w, StellarAtmospheres.Continuum(χ[:, id], η[:, id], σ[:, id]),
                                              model.temp[id])) / model.dens[id] for id in 1:nd]
        τ = zeros(nd)
        τ[1] = κ[1] * model.dm[1] / 2
        for id in 2:nd
            τ[id] = τ[id-1] + (model.dm[id] - model.dm[id-1]) / 2 * (κ[id] + κ[id-1])
        end
        reint, redif = StellarAtmospheres.divide(τ, 0.5, 0)
        wm, wr, = StellarAtmospheres.eliminate(freq, model, slope, rad, reint, redif, angles, StellarAtmospheres.Semiinfinite())
        flux = constants().SIG4P * spec.object.teff^4
        wr .+= flux .* redif
        wm0 = copy(wm)
        _, _, flxc = StellarAtmospheres.convect!(wm, wr, model, abund, ptotal, StellarAtmospheres.pressure(freq, rad), κ, τ,
                                                 reint, redif, gravity, flux; hmix = 1.0)
        @test wm != wm0
        for (id, diag, up, down, res, conv) in ((50, -6.859e6, 2.165e-2, -4.39951e6, 2.476e9, 281.743),
                                                (55, 3.801e5, 0.5953, -3.75683e6, 3.077e7, 3.49263e8),
                                                (58, 1.615e6, 3.485e-5, 1.89263e6, -1.544e8, 582.763))
            @test wm[id, id] ≈ diag rtol = 2e-3
            @test wm[id, id+1] ≈ up rtol = 2e-3
            @test wm[id, id-1] ≈ down rtol = 2e-3
            @test wr[id] ≈ res rtol = 2e-3
            @test flxc[id] ≈ conv rtol = 2e-3
        end
        @test all(==(0), flxc[1:44]) && flxc[55] > 1e8
        # without convection nothing is added
        @test StellarAtmospheres.convect!(copy(wm0), zeros(nd), model, abund, ptotal, ones(nd), κ, τ, reint, redif, gravity,
                                          flux; hmix = -1.0)[3] == zeros(nd)
    end

    @testset "corrected behaviour" begin
        c = behaviour(() -> converge(Rybicki(), spec, a, abund, start, freq; kw..., Δmax = 1e-5), Corrected())
        @test c.converged && length(c.history) <= 15
        @test all(isapprox.(c.model.temp, theirs.temp; rtol = 2e-3))
        @test agree(c.model, 1e-2)
    end
end

@testset "Cool white dwarf against TLUSTY" begin
    # the test case t100g80l of the distribution: 10000 K, log g = 8, pure hydrogen, with molecules and convection
    dir = joinpath(REF, "cwd")
    spec, kw = read(joinpath(dir, "t100g80l.5"), Spec)
    largest(m, r, f) = maximum(abs.(getfield(m, f) ./ getfield(r, f) .- 1))
    # the same at the column masses of r, linear in the logarithms: converged models keep the masses of their grey models
    function atmass(m, r, f)
        x, y = log.(m.dm), log.(getfield(m, f))
        maximum(eachindex(r.dm)) do i
            v = log(r.dm[i])
            first(x) <= v <= last(x) || return 0.0
            k = clamp(searchsortedlast(x, v), 1, length(x) - 1)
            abs(expm1(y[k] + (y[k+1] - y[k]) * (v - x[k]) / (x[k+1] - x[k]) - log(getfield(r, f)[i])))
        end
    end

    @testset "the grey model" begin
        atoms = assemble(spec; dir = REF, kw...)
        freq = sample(spec, atoms; kw...)
        @test (length(freq), freq.continuum) == (2680, 265)         # more than the 16 levels alone would need
        abund = compose(spec; dir = REF, kw...)
        # TLUSTY without the absorption of CH and OH (IOPCH = IOPOH = 0, NITER = 0), for which it takes the densities of
        # molecules of negligible pressure from deeper points
        theirs = read(joinpath(dir, "grey.7"), Model)
        grey = solve(spec, atoms, abund, freq; kw..., ch = false, oh = false)
        @test largest(grey, theirs, :dm) < 1e-6 && largest(grey, theirs, :temp) < 1e-6
        # TLUSTY computes the densities of the deepest points again before it writes the model
        @test largest(grey, theirs, :elec) < 1e-3 && largest(grey, theirs, :dens) < 1e-3
    end

    # the lines of all 16 levels need the whole table of Tremblay & Bergeron
    if haskey(ENV, "TLUSTY_DATA") && isdir(expanduser(ENV["TLUSTY_DATA"]))
        @testset "converged (TLUSTY_DATA)" begin
            root = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
            # the iterations from the model that `start` gives, by default from the grey model of this code
            function chain(start = (atoms, abund, freq) -> solve(spec, atoms, abund, freq; kw...); niter = 30)
                atoms = assemble(spec; dir = root, kw...)
                freq = sample(spec, atoms; kw...)
                abund = compose(spec; dir = root, kw...)
                converge(Rybicki(), spec, atoms, abund, start(atoms, abund, freq), freq; kw..., niter, Δmax = 1e-6)
            end
            theirs = read(joinpath(dir, "t100g80l.7"), Model)       # CHMAX = 1e-6
            c = chain()
            @test c.converged && length(c.history) <= 15
            @test atmass(c.model, theirs, :temp) < 3e-5 && atmass(c.model, theirs, :dens) < 3e-5
            @test atmass(c.model, theirs, :elec) < 3e-4
            # Corrected() computes the line profiles of each model, where TLUSTY holds those of the model that it starts
            # from. Started again from its own result until that no longer changes, TLUSTY comes to the corrected model,
            # but for the H₂⁺ opacity above 9000 K, which warms these depths by up to 0.2%
            @test behaviour(chain, DEFAULT_BEHAVIOUR).converged
            again = read(joinpath(dir, "again.7"), Model)
            start = read(joinpath(dir, "grey.7"), Model)            # on the masses of TLUSTY's models
            c = behaviour(() -> chain((args...) -> start), DEFAULT_BEHAVIOUR)
            @test c.converged
            @test atmass(c.model, theirs, :elec) > 0.1
            @test atmass(c.model, again, :temp) < 2e-3 && atmass(c.model, again, :elec) < 2e-2
            # TLUSTY 3.02 as released, which is 500 K cooler at the surface
            newer = read(joinpath(@__DIR__, "reference302", "cwd", "t100g80l.7"), Model)
            c = behaviour(chain, Tlusty302())
            @test c.converged && length(c.history) <= 15
            @test largest(c.model, newer, :temp) < 2e-4 && largest(c.model, newer, :dm) < 1e-4
            @test largest(c.model, newer, :elec) < 5e-4 && largest(c.model, newer, :dens) < 5e-4
            # the grey model as 3.02 writes it, after the hydrostatic step of the Rybicki scheme. Without CONREF
            # (ICONRS beyond NITER), which is not ported and changes the temperatures of the convection zone by 1e-3
            newer = read(joinpath(@__DIR__, "reference302", "cwd", "grey.7"), Model)
            c = behaviour(() -> chain(; niter = 0), Tlusty302())
            @test largest(c.model, newer, :temp) < 3e-5 && largest(c.model, newer, :dm) < 1e-4
            @test largest(c.model, newer, :elec) < 1e-4 && largest(c.model, newer, :dens) < 2e-4
        end
    end
end

@testset "Non-LTE white dwarf against TLUSTY" begin
    # the test case t100g80n of the distribution: the Rybicki scheme out of LTE, from the LTE model. TLUSTY's models here
    # have CHMAX = 1.e-8 and no absorption of CH and OH (IOPCH = IOPOH = 0), for which it takes the densities of
    # molecules of negligible pressure from deeper points
    dir = joinpath(REF, "cwd")
    spec, kw = read(joinpath(dir, "t100g80n.5"), Spec)
    start = read(joinpath(dir, "t100g80l.7"), Model)
    largest(m, r, f) = maximum(abs.(getfield(m, f) ./ getfield(r, f) .- 1))
    populations(m, r) = maximum(abs(a / b - 1) for (a, b) in zip(m.popul, r.popul) if b > 1e-20)
    function chain(root; kw2...)
        atoms = assemble(spec; dir = root, kw..., kw2...)
        freq = sample(spec, atoms; kw..., kw2...)
        abund = compose(spec; dir = root, kw..., kw2...)
        converge(Rybicki(), spec, atoms, abund, start, freq; kw..., Δmax = 1e-6, niter = 80, ch = false, oh = false, kw2...)
    end
    agree(c, r) = largest(c.model, r, :temp) < 1e-4 && largest(c.model, r, :dens) < 5e-4 &&
                  largest(c.model, r, :elec) < 1e-3 && populations(c.model, r) < 1e-3

    @testset "approximate profiles" begin
        theirs = read(joinpath(dir, "approx.7"), Model)            # IHYDPR = 0
        c = chain(REF; hydrogenprofile = nothing)
        @test c.converged && length(c.history) <= 65
        @test agree(c, theirs)
        @test largest(theirs, start, :temp) > 0.1                   # far from LTE
    end

    # without molecules the derivatives keep the departures from LTE, in place of solving for the populations of the
    # displaced model. TLUSTY's iterations end in NaN with IFMOL = 0, so there is no model of its own to compare; the
    # molecules of pure hydrogen at 10000 K change the model by little
    @testset "without molecules" begin
        c = chain(REF; hydrogenprofile = nothing, molecules = false)
        @test c.converged && length(c.history) <= 45
        theirs = read(joinpath(dir, "approx.7"), Model)            # TLUSTY's, with molecules
        @test largest(c.model, theirs, :temp) < 1e-3 && largest(c.model, theirs, :dens) < 1e-3
        @test largest(c.model, theirs, :elec) < 1e-2 && populations(c.model, theirs) < 2e-2
        # the two behaviours then differentiate alike, but for TLUSTY's divisor, the temperature of the deepest depth, and
        # for the neutrals that dissolve levels, which 208 lacks and which change the derivatives here by less than 1e-4
        atoms = assemble(spec; dir = REF, kw..., hydrogenprofile = nothing)
        freq = sample(spec, atoms; kw..., hydrogenprofile = nothing)
        abund = compose(spec; dir = REF, kw..., molecules = false)
        table = StellarAtmospheres.tabulate(atoms, freq)
        m, grd = c.model, zeros(length(c.model.dm))
        slope(b) = behaviour(b) do
            StellarAtmospheres.differentiate(atoms, abund, table, m, grd, StellarAtmospheres.weigh(spec.object);
                                             populations = StellarAtmospheres.track(spec, Float64))
        end
        ours, theirs = slope(DEFAULT_BEHAVIOUR), slope(Tlusty208())
        for f in (:dχ, :dη)
            @test getfield(ours, f) .* m.temp' ≈ getfield(theirs, f) .* m.temp[end] rtol = 1e-3
        end
    end

    # the profiles of Tremblay & Bergeron of all 16 levels need their whole table
    if haskey(ENV, "TLUSTY_DATA") && isdir(expanduser(ENV["TLUSTY_DATA"]))
        @testset "profiles of Tremblay (TLUSTY_DATA)" begin
            root = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
            c = chain(root)
            @test c.converged && length(c.history) <= 65
            @test agree(c, read(joinpath(dir, "nlte.7"), Model))
            # Corrected() computes the line profiles of each model: TLUSTY started again from its own result
            c = behaviour(() -> chain(root), DEFAULT_BEHAVIOUR)
            again = read(joinpath(dir, "nlteagain.7"), Model)
            @test c.converged
            @test largest(c.model, again, :temp) < 2e-3 && largest(c.model, again, :elec) < 2e-2
        end
    end
end

# test/reference/optab/table.dat holds every 2000th frequency (and the last) of TLUSTY's table optab11_7f.dat, and
# opacity.txt what TLUSTY makes of it: its frequencies and weights, and OPCTAB's opacity at temperatures and densities in
# and beyond the table.
@testset "Opacity table against TLUSTY" begin
    path = joinpath(REF, "optab", "table.dat")
    table = read(path, OpacityTable)
    @test size(table.lnκ) == (11, 7, 50) && issorted(table.ν; rev = true)     # one frequency is above frtlim
    @test repr(table) == "OpacityTable(11 temperatures, 7 densities, 50 frequencies)"
    @test length(read(path, OpacityTable; frtlim = 4.0).ν) == 51
    grid = StellarAtmospheres.sample(table; nfreqtable = 30000)
    fine = StellarAtmospheres.interpolate(table, grid.ν)
    lines = readlines(joinpath(REF, "optab", "opacity.txt"))
    errors = Float64[]
    for k in 2:37:length(lines)
        ij, ν, w = split(lines[k])
        ij = parse(Int, ij)
        push!(errors, abs(grid.ν[ij] / parse(Float64, ν) - 1), abs(grid.w[ij] / parse(Float64, w) - 1))
        for line in lines[k+1:k+36]
            T, ρ, κ = parse.(Float64, split(line))
            push!(errors, abs(StellarAtmospheres.absorb(fine, ij, T, ρ) / κ - 1))
        end
    end
    @test length(errors) > 400 && maximum(errors) < 1e-12

    κ = absorb!(zeros(30000), fine, 5777.0, 2e-7)
    @test κ[1234] == StellarAtmospheres.absorb(fine, 1234, 5777.0, 2e-7)
    @test (@allocated absorb!(κ, fine, 5777.0, 2e-7)) == 0
    @test_throws DimensionMismatch absorb!(zeros(3), fine, 5777.0, 2e-7)

    # at a point of the grid the table has its own value
    T, ρ = exp(table.lnT[4]), exp(table.lnρ[3])
    @test StellarAtmospheres.absorb(table, 7, T, ρ) ≈ exp(table.lnκ[4, 3, 7])
    @test StellarAtmospheres.sample(table).ν == table.ν

    beyond = [2 * table.ν[1], table.ν[end] / 2]
    @test all(StellarAtmospheres.absorb(StellarAtmospheres.interpolate(table, beyond), ij, T, ρ) == 1 for ij in 1:2)
    behaviour(DEFAULT_BEHAVIOUR) do
        @test all(StellarAtmospheres.absorb(StellarAtmospheres.interpolate(table, beyond), ij, T, ρ) == 0 for ij in 1:2)
    end
    @test_throws ArgumentError StellarAtmospheres.sample(table; nfreqtable = 1)
end

@testset "Gas and opacity of an opacity table against TLUSTY" begin
    case = joinpath(REF, "optab")
    spec, kw = read(joinpath(case, "g55l.5"), Spec)       # a star of 5500 K with molecules and the full table
    @test kw.table === :full && kw.rayleigh === :analytic && kw.nfreqtable == 30000
    abund = compose(spec; dir = REF, kw...)
    atoms = assemble(spec; dir = REF, kw...)
    @test isempty(atoms.levels)
    table = read(joinpath(case, "table.dat"), OpacityTable)
    grid = StellarAtmospheres.sample(table; nfreqtable = kw.nfreqtable)
    sections = tabulate(table, grid.ν)
    @test repr(sections) == "TableSections(OpacityTable(11 temperatures, 7 densities, 30000 frequencies))"
    @test tabulate(table).table === table                 # at its own frequencies it is not interpolated

    lines = readlines(joinpath(case, "gas.txt"))
    composition = Composition(abund; conserve = false)    # the mean mass of TLUSTY's Rybicki scheme
    errors = Float64[]
    for k in 1:9:length(lines)
        id = parse(Int, split(lines[k])[2])
        T, N = parse.(Float64, split(lines[k])[3:4])
        ne, ρ, ross, planck = parse.(Float64, split(lines[k+1]))
        gas = react!(composition, atoms, id, T, N)
        c = absorb(sections, T, gas.ρ, gas.ne, composition.neutrals[id])
        mean = average(grid.ν, grid.w, c, T)
        push!(errors, abs(gas.ne / ne - 1), abs(gas.ρ / ρ - 1), abs(mean[1] / gas.ρ / ross - 1),
              abs(mean[2] / gas.ρ / planck - 1))
        for line in lines[k+3:k+8]
            ij, ν, κ, σ = parse.(Float64, split(line))
            ij = Int(ij)
            push!(errors, abs(grid.ν[ij] / ν - 1), abs((c.abso[ij] - c.scat[ij]) / gas.ρ / κ - 1),
                  abs(c.scat[ij] / gas.ρ / σ - 1))
        end
    end
    @test length(errors) == 7 * 22 && maximum(errors) < 1e-11

    # He I and H₂ scatter only where TLUSTY's slip is corrected
    T, ρ, ne = 5500.0, 2e-7, 1e13
    neutrals = StellarAtmospheres.Neutrals(1e17, 1e16, 1e15, 0.0, 0.0, true)
    slip = absorb(sections, T, ρ, ne, neutrals)
    full = behaviour(() -> absorb(sections, T, ρ, ne, neutrals), Corrected())
    hydrogen = absorb(sections, T, ρ, ne, neutrals; rayleighHe = false, rayleighH2 = false)
    @test slip.scat == hydrogen.scat && all(full.scat .> slip.scat)
    @test full.scat ≈ slip.scat .+ 1e16 .* sections.rayleigh[:, 2] .+ 1e15 .* sections.rayleigh[:, 3]
    @test full.abso - full.scat ≈ slip.abso - slip.scat && full.emis == slip.emis
    @test all(==(ne * constants().THOMSON), absorb(sections, T, ρ, ne, neutrals; rayleigh = nothing).scat)
    @test absorb!(slip, sections, T, ρ, ne, neutrals) === slip
    @test_throws ArgumentError absorb(sections, T, ρ, ne, neutrals; rayleigh = :table)
    @test_throws DimensionMismatch absorb!(StellarAtmospheres.Continuum(3), sections, T, ρ, ne, neutrals)
end

@testset "LTE-grey model with an opacity table against TLUSTY" begin
    case = joinpath(REF, "optab")
    spec, kw = read(joinpath(case, "g55l.5"), Spec)       # convective, with molecules and the Rybicki scheme
    abund = compose(spec; dir = REF, kw...)
    atoms = assemble(spec; dir = REF, kw...)
    table = read(joinpath(case, "table.dat"), OpacityTable)
    sections = tabulate(table, StellarAtmospheres.sample(table; nfreqtable = kw.nfreqtable).ν)
    for (name, hmix) in (("greyconv.txt", kw.hmix), ("greyrad.txt", -1.0))
        ref = [parse.(Float64, split(line)) for line in eachline(joinpath(case, name))]
        m = solve(spec, atoms, abund, sections; kw..., hmix)
        @test count(m) == length(ref) == 70 && count(m, Levels()) == 0
        difference(x, k) = maximum(abs(x[i] / ref[i][k] - 1) for i in eachindex(x))
        @test difference(m.dm, 1) < 1e-10 && difference(m.temp, 2) < 1e-10
        @test difference(m.elec, 3) < 1e-9 && difference(m.dens, 4) < 1e-10
        # TLUSTY leaves the total particle density of a convective model unset
        hmix > 0 ? (@test all(m.totn .> 0)) : (@test difference(m.totn, 5) < 1e-10)
    end

    # with the slips corrected He I and H₂ scatter, and the equilibrium is that of each depth
    m = solve(spec, atoms, abund, sections; kw..., hmix = -1.0)
    fixed = behaviour(() -> solve(spec, atoms, abund, tabulate(table, sections.table.ν); kw..., hmix = -1.0),
                      Corrected())
    @test fixed.temp == m.temp && isapprox(fixed.dm, m.dm; rtol = 1e-2) && fixed.dm != m.dm

    @test_throws ArgumentError solve(spec, atoms, abund, sections; kw..., table = :hybrid)
    # frequencies for a table, and levels with a table
    helium, hkw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(helium; dir = REF, hkw...)
    @test_throws ArgumentError solve(spec, atoms, abund, sample(helium, a; hkw...); kw...)     # table = :full
    @test_throws ArgumentError solve(spec, a, abund, sections; kw...)
end

@testset "Rybicki scheme with an opacity table against TLUSTY" begin
    case = joinpath(REF, "optab")
    spec, kw = read(joinpath(case, "g55l.5"), Spec)
    table = read(joinpath(case, "table.dat"), OpacityTable)
    sections = tabulate(table, StellarAtmospheres.sample(table; nfreqtable = 500).ν)
    function chain(; options...)
        k = (; kw..., options..., nfreqtable = 500)
        abund = compose(spec; dir = REF, k...)
        atoms = assemble(spec; dir = REF, k...)
        start = solve(spec, atoms, abund, sections; k...)
        converge(Rybicki(), spec, atoms, abund, start, sections; k...), (; atoms, abund, start, kw = k)
    end
    # TLUSTY's model and its largest relative change in each iteration: with molecules and convection, and with neither
    for (name, options, changes) in (("rybicki.7", (;), [0.0529, 0.0299, 0.00988, 0.00277, 0.000629]),
                                     ("radiative.7", (; molecules = false, hmix = -1.0),
                                      [0.108, 0.226, 0.3, 0.282, 0.232, 0.301, 0.151, 0.0296, 0.0494, 0.131, 0.535,
                                       0.265, 0.0108, 0.000851]))
        theirs = read(joinpath(case, name), Model)
        c, = chain(; options...)
        @test c.converged && length(c.history) == length(changes)
        @test all(isapprox(h.temperature, x; rtol = 1e-2) for (h, x) in zip(c.history, changes))
        @test c.model.temp ≈ theirs.temp rtol = 3e-5
        @test c.model.dm ≈ theirs.dm rtol = 1e-5
        @test c.model.dens ≈ theirs.dens rtol = 3e-5
        @test maximum(abs.(c.model.elec ./ theirs.elec .- 1)) < 5e-4
        @test size(c.radiation.J) == (500, 70)

        # with the slips corrected the iterations converge too, to a model close by
        fixed, = behaviour(() -> chain(; options...), Corrected())
        @test fixed.converged && isapprox(fixed.model.temp, c.model.temp; rtol = 1e-3)
    end

    _, x = chain()
    @test_throws ArgumentError converge(Rybicki(), spec, x.atoms, x.abund, x.start, sections; x.kw..., table = :hybrid)
    helium, hkw = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = assemble(helium; dir = REF, hkw...)
    @test_throws ArgumentError converge(Rybicki(), spec, a, x.abund, x.start, sections; x.kw...)    # explicit levels
    frequencies = StellarAtmospheres.sample(helium, a; hkw...)
    @test_throws ArgumentError converge(Rybicki(), spec, x.atoms, x.abund, x.start, frequencies; x.kw...)

    # 3.02 divides the displacements in temperature by that of each depth, with molecules and with a table too
    for s in (sections, tabulate(x.atoms, [1.0e15]))
        @test StellarAtmospheres.scaling(s, Tlusty302(), true) === Tlusty302()
        @test StellarAtmospheres.scaling(s, Corrected(), true) === Tlusty208()
    end

    # the surface row of the matrix holds the derivative of the transfer equation with respect to the temperature below
    nd = 3
    model = Model([1e-3, 2e-3, 4e-3], [5000.0, 5100.0, 5300.0], fill(1e10, nd), fill(1e-9, nd))
    J, fK = [2.0, 1.8, 1.5], fill(0.4, nd)
    function surface(χ)
        e = StellarAtmospheres.Elements{Float64}(nd)
        StellarAtmospheres.refill!(e, zeros(nd, nd), zeros(nd), 5e14, 1.0, J, fK, 0.5, 0.5, 0.3, 0.1, χ,
                                   [0.5, 0.6, 0.7], zeros(nd), [0.0, 1.0, 0.0], zeros(nd), zeros(nd), model,
                                   zeros(nd), zeros(nd))
        e.vr[1], e.uc[1]
    end
    χ, h = [400.0, 500.0, 700.0], 1e-4
    slope = (first(surface(χ .+ [0, h, 0])) - first(surface(χ .- [0, h, 0]))) / 2h
    @test last(surface(χ)) ≈ -slope rtol = 1e-6
end

@testset "Rybicki scheme with an opacity table beside explicit levels" begin
    case = joinpath(REF, "optab")
    spec, kw = read(joinpath(case, "hybrid.5"), Spec)                   # H⁻ and H explicit, the rest in the table
    table = read(joinpath(case, "hmc.dat"), OpacityTable)               # without the opacity of H, Mg and Ca
    abund = compose(spec; dir = REF, kw...)
    atoms = assemble(spec; dir = REF, kw...)
    freq = StellarAtmospheres.sample(spec, atoms, table; kw...)
    start = read(joinpath(case, "rybicki.7"), Model)
    theirs = read(joinpath(case, "hybrid.7"), Model)
    solveit(; grid = freq) = converge(Rybicki(), spec, atoms, abund, start, grid; kw...)

    @testset "grid" begin
        sections = freq.treatment.background
        @test freq.treatment.edges < freq.continuum < length(freq)
        @test sections.ν == freq.ν && :iophem in sections.table.included && !(:iophmi in sections.table.included)
        @test all(in(freq.ν[1:freq.continuum]), StellarAtmospheres.sample(table; nfreqtable = kw.nfreqtable).ν)
        kept = StellarAtmospheres.sample(spec, atoms, table; kw..., keepopacity = true)
        @test isempty(kept.treatment.background.table.included) && kept.ν == freq.ν
        # the cross-sections at some of the frequencies take the opacity of the table at those
        cross = StellarAtmospheres.tabulate(atoms, freq)
        points = 1:7:length(freq)
        χ = first(StellarAtmospheres.opacify(atoms, cross, theirs))
        @test first(StellarAtmospheres.opacify(atoms, cross[points], theirs)) ≈ χ[points, :] rtol = 1e-12
    end

    @testset "against TLUSTY" begin
        c = solveit()
        @test c.converged && length(c.history) == 9
        changes = [0.0352, 0.00739, 0.00189, 0.000414, 7.85e-5, 2.84e-5, 1.19e-5, 4.85e-6]
        @test all(isapprox(h.temperature, x; rtol = 2e-2) for (h, x) in zip(c.history[2:end], changes))
        @test c.model.temp ≈ theirs.temp rtol = 2e-5
        @test c.model.dens ≈ theirs.dens rtol = 2e-4
        @test maximum(abs.(c.model.elec ./ theirs.elec .- 1)) < 2e-4
        @test c.model.totn ≈ theirs.totn rtol = 5e-5
        floor = 1e-6 .* maximum(theirs.popul; dims = 1)
        @test all(isapprox.(c.model.popul, theirs.popul; rtol = 1e-3, atol = 0) .|
                  (abs.(c.model.popul .- theirs.popul) .< floor))
    end

    @testset "corrected behaviour" begin
        fixed = behaviour(() -> solveit(; grid = StellarAtmospheres.sample(spec, atoms, table; kw...)), Corrected())
        @test fixed.converged && length(fixed.history) <= 12
        # beyond the frequencies of the table TLUSTY takes 1 cm²/g, which cools its surface; deeper the models agree
        @test fixed.model.temp[1] > 1.1theirs.temp[1]
        @test maximum(abs.(fixed.model.temp[40:end] ./ theirs.temp[40:end] .- 1)) < 5e-3
    end

    @testset "what does not take such a grid" begin
        S = StellarAtmospheres
        @test_throws ArgumentError S.sample(spec, atoms; kw...)                             # without its table
        @test_throws ArgumentError S.sample(spec, atoms, table; kw..., table = nothing)
        @test_throws ArgumentError S.sample(spec, atoms, table; kw..., ntail = 0)
        @test_throws ArgumentError S.sample(spec, atoms, table; kw..., sampling = :opacity)
        @test_throws ArgumentError converge(Rybicki(), spec, atoms, abund, start, freq; kw..., table = :full)
        @test_throws ArgumentError converge(Feautrier(), spec, atoms, abund, start, freq; kw...)
        @test_throws ArgumentError solve(spec, atoms, abund, freq; kw...)
    end

    # TLUSTY's test case g55nryb, with Mg and Ca explicit too: it takes the table of 115 MB and the data of TLUSTY
    if haskey(ENV, "TLUSTY_FULL") && haskey(ENV, "TLUSTY_DATA")
        @testset "test case g55nryb of TLUSTY (TLUSTY_FULL)" begin
            root = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
            full, fkw = read(joinpath(case, "g55nryb.5"), Spec)
            opacities = read(joinpath(root, "data", "optab11_7hmc.dat"), OpacityTable)
            composition = compose(full; dir = root, fkw...)
            levels = assemble(full; dir = root, fkw...)
            grid = StellarAtmospheres.sample(full, levels, opacities; fkw...)
            @test length(grid) == 40762
            c = converge(Rybicki(), full, levels, composition, read(joinpath(case, "g55l.7"), Model), grid; fkw...)
            r = read(joinpath(case, "g55nryb.7"), Model)
            @test c.converged && length(c.history) == 8
            @test c.model.temp ≈ r.temp rtol = 2e-5
            @test c.model.dens ≈ r.dens rtol = 2e-4
            @test maximum(abs.(c.model.elec ./ r.elec .- 1)) < 2e-4
            floor = 1e-6 .* maximum(r.popul; dims = 1)
            @test all(isapprox.(c.model.popul, r.popul; rtol = 1e-3, atol = 0) .| (abs.(c.model.popul .- r.popul) .< floor))

            # TLUSTY 3.02: its test case g55l and, from that, g55nryb
            newer = joinpath(@__DIR__, "reference302", "optab")
            largest(m, r, f) = maximum(abs.(getfield(m, f) ./ getfield(r, f) .- 1))
            behaviour(Tlusty302()) do
                cool, ckw = read(joinpath(case, "g55l.5"), Spec)
                table = read(joinpath(root, "data", "optab11_7f.dat"), OpacityTable)
                sections = tabulate(table, StellarAtmospheres.sample(table; nfreqtable = ckw.nfreqtable).ν)
                abund, atoms = compose(cool; dir = root, ckw...), assemble(cool; dir = root, ckw...)
                c = converge(Rybicki(), cool, atoms, abund, solve(cool, atoms, abund, sections; ckw...), sections; ckw...)
                r = read(joinpath(newer, "g55l.7"), Model)
                @test c.converged && length(c.history) == 5
                @test largest(c.model, r, :temp) < 1e-4 && largest(c.model, r, :dm) < 1e-4
                @test largest(c.model, r, :elec) < 5e-4 && largest(c.model, r, :dens) < 1e-4

                composition, levels = compose(full; dir = root, fkw...), assemble(full; dir = root, fkw...)
                grid = StellarAtmospheres.sample(full, levels, opacities; fkw...)
                c = converge(Rybicki(), full, levels, composition, r, grid; fkw...)
                r = read(joinpath(newer, "g55nryb.7"), Model)
                @test c.converged && length(c.history) == 10
                @test largest(c.model, r, :temp) < 1e-4 && largest(c.model, r, :dens) < 1e-4
                @test largest(c.model, r, :elec) < 1e-3
                floor = 1e-6 .* maximum(r.popul; dims = 1)
                # neutral Mg and Ca are 1.2% apart, where TLUSTY's two schemes differ by as much
                @test all(isapprox.(c.model.popul, r.popul; rtol = 2e-2, atol = 0) .| (abs.(c.model.popul .- r.popul) .< floor))
            end
        end
    end
end

@testset "Complete linearization with an opacity table and a held structure" begin
    S = StellarAtmospheres
    case = joinpath(REF, "optab")
    spec, kw = read(joinpath(case, "hnres.5"), Spec)                    # H⁻ and H explicit, the rest in the table
    table = read(joinpath(case, "hmc.dat"), OpacityTable)
    abund = compose(spec; dir = REF, kw...)
    atoms = assemble(spec; dir = REF, kw...)
    freq = S.sample(spec, atoms, table; kw...)
    start = read(joinpath(case, "rybicki.7"), Model)
    theirs = read(joinpath(case, "hnres.7"), Model)
    solveit(; kwargs...) = converge(Feautrier(), spec, atoms, abund, start, freq; kw..., kwargs...)
    held(m) = all(f -> isapprox(getfield(m, f), getfield(start, f); rtol = 1e-12), (:temp, :elec, :dens))
    floor = 1e-10 .* maximum(theirs.popul; dims = 1)
    agrees(m, rtol) = all(isapprox.(m.popul, theirs.popul; rtol, atol = 0) .| (theirs.popul .< floor))

    @testset "against TLUSTY" begin
        @test kw.fixmodel === true && kw.table === :hybrid && kw.molecules === true
        c = solveit()
        @test c.converged && length(c.history) <= 12
        @test all(isapprox(h.change, x; rtol = 6e-2) for (h, x) in zip(c.history, [0.107, 0.0374, 0.0142, 0.00548]))
        @test held(c.model) && agrees(c.model, 1e-3)
    end

    @testset "corrected behaviour" begin
        fixed = behaviour(() -> solveit(), Corrected())
        @test fixed.converged && length(fixed.history) <= 10
        @test held(fixed.model)
    end

    @testset "what does not take such a model" begin
        @test_throws ArgumentError solveit(; fixmodel = false)                  # the structure is not solved for
        plain = compose(spec; dir = REF, kw..., molecules = false)              # nor for levels in LTE
        grid = S.sample(spec, atoms; kw..., table = nothing)
        @test_throws "in LTE" converge(Feautrier(), spec, atoms, plain, start, grid; kw..., fixmodel = false, table = nothing)
        disk = first(read(joinpath(REF, "disk", "d1nl.5"), Spec))
        @test_throws "disk" converge(Feautrier(), disk, atoms, abund, start, freq; kw...)
    end

    # TLUSTY's test case g55nres, with Mg and Ca explicit too: it takes the table of 115 MB and the data of TLUSTY
    if haskey(ENV, "TLUSTY_FULL") && haskey(ENV, "TLUSTY_DATA")
        @testset "test case g55nres of TLUSTY (TLUSTY_FULL)" begin
            root = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
            full, fkw = read(joinpath(case, "g55nres.5"), Spec)
            opacities = read(joinpath(root, "data", "optab11_7hmc.dat"), OpacityTable)
            composition = compose(full; dir = root, fkw...)
            levels = assemble(full; dir = root, fkw...)
            grid = S.sample(full, levels, opacities; fkw...)
            initial = read(joinpath(case, "g55l.7"), Model)
            c = converge(Feautrier(), full, levels, composition, initial, grid; fkw...)
            r = read(joinpath(case, "g55nres.7"), Model)
            @test c.converged && length(c.history) == 28
            @test c.model.temp ≈ r.temp rtol = 1e-12
            @test c.model.elec ≈ r.elec rtol = 1e-12
            @test c.model.dens ≈ r.dens rtol = 1e-12
            small = 1e-10 .* maximum(r.popul; dims = 1)
            # all but Ca III at the surface
            @test count(.!(isapprox.(c.model.popul, r.popul; rtol = 1e-3, atol = 0) .| (r.popul .< small))) <= 1
        end
    end
end

# An isothermal atmosphere, deep enough to be semi-infinite, has J = B √λ / (1 + √λ) at its surface, where λ is the part
# of the extinction that is not scattering, and without scattering H = B/4
@testset "Formal solvers of the spectrum" begin
    S = StellarAtmospheres
    angles, ν, nd = Angles(3), 2.0e15, 100
    m = [exp10(x) for x in range(-8, 3; length = nd)]
    T, ρ, χ = fill(2.0e4, nd), ones(nd), ones(nd)
    B = S.planck(ν, T[1])
    for λ in (1.0, 0.5, 0.01)
        σ = (1 - λ) .* χ
        J = solve(Hermite(), angles, ν, m, T, ρ, χ, λ * B .* χ, σ)
        @test J isa Vector && length(J) == nd
        @test J[1] ≈ B * sqrt(λ) / (1 + sqrt(λ)) rtol = 1e-3
        @test J[end] ≈ B rtol = 1e-3
    end
    @test solve(Discontinuous(), angles, ν, m, T, ρ, χ, fill(B, nd)) ≈ B / 4 rtol = 1e-6

    short = [1.0, 2.0]
    @test_throws ArgumentError solve(Hermite(), angles, ν, short, short, short, short, short, short)
    @test_throws ArgumentError solve(Discontinuous(), angles, ν, short, short, short, short, short)
    @test_throws DimensionMismatch solve(Hermite(), angles, ν, m, T, ρ, χ, χ, short)
    @test_throws DimensionMismatch solve(Discontinuous(), angles, ν, m, T, ρ, χ, short)
end

# The continuum that Synspec computes for the model hhe35nl of the tests
@testset "Continuum spectrum against Synspec" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
    rows = [parse.(Float64, split(line)) for line in eachline(joinpath(REF, "hhe", "hhe35nl.cont"))]
    λ, H = first.(rows), last.(rows)
    s = synthesize(spec, atoms, model, λ; kw...)
    @test length(s) == 12 && s.λ == λ
    @test all(isapprox.(s.H, H; rtol = 3e-6))                  # the file has six figures
    @test sprint(show, s) == "Spectrum(12 wavelengths)"

    @testset "corrected behaviour" begin
        fixed, theirs = behaviour(Corrected()) do
            ν = constants().LIGHT ./ λ
            radiation, _ = StellarAtmospheres.trace(Feautrier(), spec, atoms, StellarAtmospheres.tabulate(atoms, ν), model)
            synthesize(spec, atoms, model, λ; kw...), radiation.H .* ν .^ 2 ./ constants().LIGHT
        end
        # without the Rayleigh scattering of the protons, the continuum that TLUSTY's formal solution gives
        @test all(1.15 .< fixed.H ./ H .< 1.19)
        @test all(isapprox.(fixed.H, theirs; rtol = 0.01))
    end

    @testset "without Rayleigh scattering" begin
        none = synthesize(spec, atoms, model, λ; kw..., rayleighH = false)        # that of the protons too
        @test all(1.15 .< none.H ./ H .< 1.19)
    end

    @testset "what does not take such a spectrum" begin
        @test_throws ArgumentError synthesize(spec, atoms, model, [-1.0])
        # no depth of this model is cool enough for molecules
        @test synthesize(spec, atoms, model, λ; kw..., dir = REF, molecules = true).H ≈ s.H rtol = 1e-6
        dwarf = read(joinpath(REF, "cwd", "t100g80l.7"), Model)             # with the populations of other levels
        @test_throws "populations" synthesize(spec, atoms, dwarf, λ)
    end
end

@testset "Line list of Synspec" begin
    records = """
        140.0000 26.01 -2.000  100000.000 1.5  -20000.000 2.5   9.00  -6.00  -7.00 0
        140.1000  6.00-17.194   21648.010 0.0   90883.84461.0   0.00   0.00   0.00 0
        140.2000 12.02 -1.000   10000.000 0.5   80000.000 1.5   0.00   0.00   0.00 1
           1.0 2.0 3.0 4.0 0 0 0
        140.3000  2.01 -1.000   10000.000 0.5   80000.000 1.5   0.00   0.00   0.00 0  1  0  0  2  0  0
        140.9000 26.01 -2.000  100000.000 1.5
        141.0000 28.03  0.500   10000.000 0.5   80000.000 1.5   0.00   0.00   0.00 0
        """
    list = read(IOBuffer(records), LineList)
    # neither the record that does not parse nor the one that is too short
    @test [(l.atom, l.stage) for l in list] == [(26, 2), (12, 3), (2, 2), (28, 4)]
    @test list[1].λ ≈ 1400
    @test list[1].E == (20000.0, 100000.0) && list[1].J == (2.5, 1.5)                 # the lower level first
    @test list[1].γ == (9.0, -6.0, -7.0)
    @test length(read(IOBuffer(records), LineList; λ = (1401, 1405))) == 2
    @test sprint(show, list) == "LineList(4 lines)"
end

# The lines that Synspec selects for the model hhe35nl of the tests between 1400 and 1410 Å, with their parameters
@testset "Line selection against Synspec" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
    list = read(joinpath(REF, "hhe", "hhe35nl.list"), LineList)
    rows = [parse.(Float64, split(line)) for line in eachline(joinpath(REF, "hhe", "hhe35nl.lines"))]
    filter!(row -> row[1] < 3100, rows)                        # not the line of gallium, above zinc
    λ = [1400.0, 1410.0]
    chosen = @test_logs (:warn, r"elements above zinc") select(list, spec, atoms, model, λ; depth = 50, kw...)

    @test length(chosen) == length(rows)
    @test all(c -> isbits(c), chosen)
    @test [100 * c.line.atom + c.line.stage for c in chosen] == first.(rows)
    column(k) = getindex.(rows, k)
    @test [c.ν for c in chosen] ≈ column(2) rtol = 1e-14
    close(f, k, rtol) = all(isapprox.(f.(chosen), column(k); rtol))
    @test close(c -> c.χ[1], 3, 2e-7)                          # Synspec keeps these in single precision
    @test close(c -> c.χ[2], 4, 2e-7)
    @test close(c -> c.gf, 5, 2e-7)
    @test close(c -> c.γ[1], 6, 2e-7)
    @test close(c -> c.γ[2], 7, 2e-7)
    @test close(c -> c.γ[3], 8, 2e-7)
    # Synspec has other partition functions for the highest ions of nitrogen
    @test all(isapprox(c.reach, row[9]; rtol = c.line.atom == 7 ? 2e-4 : 3e-6) for (c, row) in zip(chosen, rows))

    quiet(; kw2...) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        select(list, spec, atoms, model, λ; kw..., kw2...)
    end
    @test length(quiet(depth = 50, strength = 1.0)) < length(chosen)
    @test all(c -> 1395 <= c.line.λ <= 1415, quiet(depth = 50, cutoff = 5))
    corrected = behaviour(Corrected()) do
        quiet(depth = 50)
    end
    @test length(corrected) == length(chosen)                  # the window is narrow

    @test_throws ArgumentError quiet(depth = 71)
    @test_throws ArgumentError quiet(strength = 0)
    @test length(quiet(depth = 50, molecules = true, dir = REF)) == length(chosen)      # none at the depths of a hot star
    @test_throws ArgumentError StellarAtmospheres.ionize(1, 10, 1e4, 1e12)
    fraction = StellarAtmospheres.ionize(26, 9, model.temp[50], model.elec[50])
    u = [StellarAtmospheres.partition(26, j, model.temp[50], model.elec[50], 100.0)[1] for j in 1:9]
    @test all(>=(0), fraction)
    @test sum(fraction .* u) ≈ 1 rtol = 1e-2
end

# The spectrum with lines that Synspec computes for the model hhe35nl of the tests between 1400 and 1410 Å. Synspec has
# other partition functions for the highest ions of carbon, nitrogen and oxygen, so their lines are left out.
@testset "Spectrum with lines against Synspec" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
    all_lines = read(joinpath(REF, "hhe", "hhe35nl.list"), LineList)
    list = LineList(filter(l -> !(l.atom in 6:8), all_lines))
    rows = [parse.(Float64, split(line)) for line in eachline(joinpath(REF, "hhe", "hhe35nl.spec"))
            if !startswith(line, "#")]
    theirs = [filter(row -> row[1] == k, rows) for k in 1:11]
    flux = [row[5] for row in rows if row[5] != 0]
    λ = [1400.0, 1410.0]
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    chosen = quiet(() -> select(list, spec, atoms, model, λ; depth = 50, kw...))
    grid = sample(chosen, model, (1400, 1410); spacing = 0.01, depth = 50, kw...)

    @test length(grid) == length(flux) == 1199
    @test issorted(grid) && extrema(grid) == (1400, 1410)
    @test length(grid.intervals) == 11 && length.(grid.members) == [Int(t[1][2]) for t in theirs]
    @test all(first(b) == last(a) for (a, b) in zip(grid.intervals, grid.intervals[2:end]))
    @test sprint(show, grid) == "SpectralGrid(1199 wavelengths, $(length(chosen)) lines)"
    @test repr("text/plain", grid) == sprint(show, grid)
    ν = constants().LIGHT ./ grid
    for (points, t) in zip(grid.intervals, theirs)
        @test ν[points] ≈ getindex.(t, 3) rtol = 1e-14
    end

    # the line opacity of each interval at depth 50
    n, broadening = StellarAtmospheres.perturbers(spec, atoms, model; kw...)
    for (points, members, t) in zip(grid.intervals, grid.members, theirs)
        ends = [ν[first(points)], ν[last(points)]]
        χ, _, _ = StellarAtmospheres.absorb(spec, atoms, StellarAtmospheres.tabulate(atoms, ends), model; kw...)
        κ = zeros(length(points))
        StellarAtmospheres.blend!(κ, similar(κ), ν[points], sum(ends) / 2, grid.lines, members, atoms,
                                  view(model.popul, :, 50), model.temp[50], model.elec[50],
                                  broadening[50], n[50], 1e-4 * (χ[1, 50] + χ[2, 50]) / 2, 2.0)
        @test κ ≈ getindex.(t, 4) rtol = 2e-6
    end

    s = synthesize(spec, atoms, model, grid; kw...)
    @test s.λ == grid
    @test all(isapprox.(s.H, flux; rtol = 5e-6))              # the file has six figures
    whole = quiet(() -> synthesize(spec, atoms, model, (1400, 1410), list; spacing = 0.01, depth = 50, kw...))
    @test whole.H == s.H

    # a list that ends before the spectrum does, and no lines at all
    early = filter(l -> l.line.λ < 1403, chosen)
    for lines in (early, empty(chosen))
        short = sample(lines, model, (1400, 1410); spacing = 0.01, depth = 50, kw...)
        @test issorted(short) && extrema(short) == (1400, 1410) && maximum(diff(short)) < 0.011
        @test all(isfinite, synthesize(spec, atoms, model, short; kw...).H)
    end

    @testset "corrected behaviour" begin
        behaviour(Corrected()) do
            fine = sample(chosen, model, (1400, 1410); depth = 50, kw...)
            @test issorted(fine) && extrema(fine) == (1400, 1410) && length(fine.intervals) == 1
            spacing = 4.3e-8 * sqrt(model.temp[50]) * 1405            # the default
            @test maximum(diff(fine)) <= spacing
            centers = [c.line.λ for c in chosen if 1400 < c.line.λ < 1410]
            @test all(c -> minimum(abs.(fine .- c)) <= 0.14 * spacing, centers)

            with = synthesize(spec, atoms, model, fine; kw...)
            without = synthesize(spec, atoms, model, fine.λ; kw...)
            @test all(with.H .< without.H) && minimum(with.H ./ without.H) < 0.5
            @test synthesize(spec, atoms, model, fine.λ, empty(chosen); hydrogen = false, kw...).H == without.H
            @test all(synthesize(spec, atoms, model, fine.λ, empty(chosen); kw...).H .< without.H)
            # each wavelength is on its own; the lines chosen with Tlusty208 differ by the Doppler widths of the choice
            some = [1, 100, length(fine)]
            @test synthesize(spec, atoms, model, fine[some], chosen; kw...).H == with.H[some]
            @test quiet(() -> synthesize(spec, atoms, model, fine[some], list; depth = 50, kw...)).H ≈ with.H[some] rtol = 1e-3
        end
        # the same wavelengths without a grid, as Synspec computes the lines
        t = synthesize(spec, atoms, model, grid.λ, chosen; kw...)
        @test t.H ≈ s.H rtol = 0.05
    end

    @testset "one line" begin
        behaviour(Corrected()) do
            line = first(c for c in chosen if 1404 < c.line.λ < 1406)
            x = collect(range(line.line.λ - 3, line.line.λ + 3; length = 60001))
            χ, η = zeros(length(x), length(model.dm)), zeros(length(x), length(model.dm))
            # a continuum so weak that the line is counted over the whole range
            χ .= 1e-30
            absorb!(χ, η, x, [line], spec, atoms, model; kw...)
            ν = constants().LIGHT ./ x
            id = 50
            κ = χ[:, id] .- 1e-30
            total = sum(i -> (κ[i] + κ[i+1]) / 2 * (ν[i] - ν[i+1]), 1:length(x)-1)
            T = model.temp[id]
            N, _ = StellarAtmospheres.perturbers(spec, atoms, model; kw...)
            strength = exp(line.gf - line.χ[1] / T) * N[id][line.line.atom][line.line.stage]
            # the integral of the profile over frequency, less what the wings lose beyond the range
            @test total ≈ sqrt(π) * strength * (1 - exp(-constants().HK * line.ν / T)) rtol = 1e-2
            # in local thermodynamic equilibrium the emission is the absorption times the Planck function
            B = constants().BN .* (ν .* 1e-15) .^ 3 ./ expm1.(constants().HK .* ν ./ T)
            @test η[:, id] ≈ κ .* B rtol = 1e-10
        end
    end

    @testset "Voigt function of Kurucz" begin
        # the branches: small damping near and far from the center, middling damping, and large damping
        # Kurucz is within 2% of the function that TLUSTY has, which is exact to rounding
        for (v, a) in ((0.0, 0.01), (2.5, 0.1), (12.0, 0.01), (0.5, 0.5), (3.0, 0.5), (1.0, 2.0))
            @test StellarAtmospheres.convolve(Tlusty208(), v, a) ≈
                  StellarAtmospheres.convolve(Corrected(), v, a) rtol = 2e-2
        end
    end

    helium = StellarAtmospheres.SelectedLine(SpectralLine(1405.0, 2, 1, -1.0, (0.0, 71000.0), (0.0, 1.0),
                                                          (0.0, 0.0, 0.0)),
                                             constants().LIGHT / 1405, -6.0, (0.0, 1.0e5), (1.0e8, 1.0e-6, 1.0e-8),
                                             1.0e11)
    @test_logs (:warn, r"helium") synthesize(spec, atoms, model, [1405.0], [helium]; kw...)
    # with `ionizedhelium` the He II lines of the list are left out, as their profiles are computed apart
    ionized = StellarAtmospheres.SelectedLine(SpectralLine(1405.0, 2, 2, -1.0, (0.0, 71000.0), (0.0, 1.0),
                                                           (0.0, 0.0, 0.0)),
                                              helium.ν, helium.gf, helium.χ, helium.γ, helium.reach)
    @test_logs synthesize(spec, atoms, model, [1405.0], [ionized]; ionizedhelium = true, kw...)
    @test_logs synthesize(spec, atoms, model, sample([ionized], model, (1404, 1406); kw...);
                          ionizedhelium = true, kw...)
    @test_logs (:warn, r"helium") synthesize(spec, atoms, model,
                                             sample([helium], model, (1404, 1406); kw...); kw...)

    @test_throws ArgumentError synthesize(spec, atoms, model, [1401.0, 1400.0], chosen; kw...)
    @test_throws ArgumentError synthesize(spec, atoms, model, [-1.0], chosen; kw...)
    @test_throws DimensionMismatch absorb!(zeros(2, 2), zeros(2, 2), [1400.0, 1401.0], chosen, spec, atoms, model; kw...)
    @test_throws ArgumentError sample(chosen, model, (1410, 1400))
    @test_throws ArgumentError sample(chosen, model, (1400, 1410); spacing = 0)
    @test_throws ArgumentError sample(chosen, model, (1400, 1410); depth = 71)
    @test_throws ArgumentError sample(chosen, model, (1400, 1410); nfreqs = 4)
end

@testset "Hydrogen and He II lines against Synspec" begin
    spec, kw = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(REF, "hhe", "hhe35nl.7"), Model)
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    table(name) = [parse.(Float64, split(line)) for line in eachline(joinpath(REF, "hhe", name))
                   if !startswith(line, "#")]
    ND, id = length(model.dm), 50

    # the grid, the opacity and emissivity of each gas at depth 50, and the flux of one run of Synspec
    function compare(name, range, rows; options...)
        list = quiet(() -> read(joinpath(REF, "hhe", name), LineList))
        chosen = quiet(() -> select(list, spec, atoms, model, collect(range); depth = id, kw..., options...))
        grid = sample(chosen, model, range; spacing = 0.01, depth = id, kw..., options...)
        at = [grid.intervals[Int(r[1])][Int(r[2])] for r in rows]
        @test constants().LIGHT ./ grid[at] ≈ getindex.(rows, 3) rtol = 1e-7
        s = quiet(() -> synthesize(spec, atoms, model, grid; kw..., options...))
        written = [(i, r[4]) for (i, r) in zip(at, rows) if r[4] != 0]
        @test s.H[first.(written)] ≈ last.(written) rtol = 5e-5
        grid, at
    end

    function profiles(h, grid, rows, at, column; rtol)
        for k in eachindex(grid.intervals)
            points = grid.intervals[k]
            mine = [i for (i, r) in enumerate(rows) if r[1] == k]
            j = at[mine] .- first(points) .+ 1
            # at Synspec's own frequencies, from which the grid differs by rounding
            λ = grid[points]
            λ[j] = constants().LIGHT ./ getindex.(rows[mine], 3)
            χ, η = zeros(length(points), ND), zeros(length(points), ND)
            StellarAtmospheres.blend!(χ, η, λ, h)
            @test χ[j, id] ≈ getindex.(rows[mine], column) rtol = rtol
            @test η[j, id] ≈ getindex.(rows[mine], column + 1) rtol = rtol
        end
    end

    # Lyman α of H and the series of He II that ends on n = 2, with the approximate profiles
    rows = table("lya.spec")
    grid, at = compare("lya.list", (1210, 1220), rows; ionizedhelium = true)
    hydrogen = StarkLines{1}(spec, atoms, model; kw...)
    helium = StarkLines{2}(spec, atoms, model; kw...)
    profiles(hydrogen, grid, rows, at, 5; rtol = 3e-6)
    profiles(helium, grid, rows, at, 7; rtol = 3e-6)
    @test sprint(show, hydrogen) == "StarkLines{1}(H I)" && sprint(show, helium) == "StarkLines{2}(He II)"

    # Hα from the table of Tremblay and Bergeron, and the He II line 4 → 6 from that of Schoening and Butler
    rows = table("ha.spec")
    options = (; ionizedhelium = true, hydrogenprofile = :tremblay, dir = REF)
    grid, at = compare("ha.list", (6550, 6575), rows; options...)
    hydrogen = StarkLines{1}(spec, atoms, model; kw..., options...)
    profiles(hydrogen, grid, rows, at, 5; rtol = 3e-6)
    helium = StarkLines{2}(spec, atoms, model; kw..., heliumprofile = :schoening, dir = REF)
    λ = constants().LIGHT ./ getindex.(rows, 3)
    χ, η = zeros(length(λ)), zeros(length(λ))
    StellarAtmospheres.absorb!(χ, η, λ, helium, [(4, 6)], id)
    ν = getindex.(rows, 3)
    x = exp.(-constants().HK .* ν ./ model.temp[id])
    @test χ ≈ getindex.(rows, 7) .- x .* getindex.(rows, 8) rtol = 3e-6
    @test η ≈ x .* constants().BN .* (ν .* 1e-15) .^ 3 .* getindex.(rows, 8) rtol = 3e-6

    # the series that begin far from the ultraviolet, and each wavelength on its own
    infrared = [4.0e4, 7.5e4, 5.5e5]
    for h in (hydrogen, helium)
        χ, η = zeros(3, ND), zeros(3, ND)
        absorb!(χ, η, infrared, h)
        @test all(isfinite, χ) && all(>(0), view(η, :, id))
        one, other = zeros(1, ND), zeros(1, ND)
        StellarAtmospheres.blend!(one, other, infrared[2:2], h)
        @test one == χ[2:2, :] && other == η[2:2, :]
    end
    # no hydrogen lines shortward of the Lyman limit, nor far from any series
    χ, η = zeros(2, ND), zeros(2, ND)
    absorb!(χ, η, [900.0, 3000.0], hydrogen)
    @test all(iszero, χ) && all(iszero, η)

    behaviour(Corrected()) do
        s = synthesize(spec, atoms, model, collect(1214.0:0.5:1218.0), SelectedLine{Float64}[];
                       ionizedhelium = true, kw...)
        without = synthesize(spec, atoms, model, s.λ, SelectedLine{Float64}[]; hydrogen = false, kw...)
        @test all(isfinite, s.H) && minimum(s.H ./ without.H) < 0.5
    end

    # what the model of the reference does not reach: the far wing of a higher line, where the impacts shift it,
    far(b) = behaviour(() -> StellarAtmospheres.starkir(5, 7, 1.0e4, 1.0e16, 30.0, 1.0e13), b)
    @test far(Corrected()) > far(Tlusty208())
    # the center of a tabulated line of He II,
    center(b) = behaviour(() -> StellarAtmospheres.calibrate(helium, 4, 6, 1.0)[2], b)
    exact = StellarAtmospheres.HELIUM_WAVELENGTH[1] / (1 / 16 - 1 / 36)
    @test exact ≈ 6561.7 rtol = 1e-5                     # in vacuum, as the wavelengths of a spectrum are
    @test center(Corrected()) == exact && center(Tlusty208()) != exact
    # a gas hotter than a table, where Synspec keeps the width that it had before,
    heated = StarkLines{2}(spec, atoms, model; kw..., heliumprofile = :schoening, dir = REF)
    table46 = heated.tables[(4, 6)]
    heated.T[id], heated.ne[id] = 1.0e6, exp10(table46.ne[2])
    function wings(b, measure)
        out = zeros(length(table46.Δλ))
        behaviour(() -> StellarAtmospheres.tabulate!(out, heated, table46, (4, 6), id, (measure, 1.0)), b)
        out
    end
    @test wings(Corrected(), 0.0) == wings(Corrected(), 50.0)
    @test wings(Tlusty208(), 0.0) != wings(Tlusty208(), 50.0)
    # and a white dwarf, in which more lines of He II count
    dwarf = StarkLines{2,Float64}((name === :logg ? 8.0 : getfield(helium, name) for name in fieldnames(StarkLines))...)
    few, many = StellarAtmospheres.select(helium, 4600.0, 4750.0), StellarAtmospheres.select(dwarf, 4600.0, 4750.0)
    @test issubset(few, many) && length(many) > length(few)

    @test_throws ArgumentError StarkLines{1}(spec, atoms, model; kw..., hydrogenprofile = :stark)
    @test_throws ArgumentError StarkLines{2}(spec, atoms, model; kw..., heliumprofile = :lemke)
    @test_throws DimensionMismatch absorb!(zeros(2, 2), zeros(2, 2), [6560.0, 6561.0], hydrogen)

    # the wavelengths of a list are in air beyond 2000 Å
    record(λ) = "$λ 26.00 -1.000 0.000 4.0 50000.000 3.0 0.00 0.00 0.00 0"
    mktempdir() do dir
        path = joinpath(dir, "air.list")
        write(path, record(150.0) * "\n" * record(656.28) * "\n")
        short, long = read(path, LineList)
        @test short.λ ≈ 1500.0 rtol = 1e-7
        @test long.λ ≈ 6564.614 rtol = 1e-6
    end
end

# A Kurucz model of 9750 K, its spectrum with lines and its continuum, which Synspec computes between 1400 and 1402 Å
@testset "Kurucz model against Synspec" begin
    dir = joinpath(REF, "kurucz")
    spec, kw = read(joinpath(dir, "k9750.5"), Spec; dir = REF)
    atoms = assemble(spec; dir = REF, kw...)
    deck = read(joinpath(dir, "ap00t9750g40k2.dat"), Kurucz)
    @test (deck.teff, deck.logg, length(deck)) == (9750, 4, 64)
    @test all(==(2.0e5), deck.vturb) && issorted(deck.dm)
    @test sprint(show, deck) == "Kurucz(Teff = 9750.0, log g = 4.0, 64 depths)"
    model = Model(deck, spec, atoms; kw..., molecules = true, dir = REF)
    @test length(model.dm) == 63 && model.temp == deck.temp[2:end]     # Synspec leaves out the outermost depth
    @test length(model.totn) == 63 && any(model.elec .!= deck.elec[2:end])     # molecules take some electrons
    corrected = behaviour(() -> Model(deck, spec, atoms; kw..., dir = REF), Corrected())
    @test length(corrected.dm) == 64 && corrected.elec == deck.elec && isempty(corrected.totn)

    list = read(joinpath(dir, "k9750.list"), LineList)
    rows(f) = [parse.(Float64, split(l)) for l in eachline(joinpath(dir, f))]
    chosen = select(list, spec, atoms, model, [1400.0, 1402.0]; depth = 50, kw..., molecules = true, dir = REF)
    @test length(chosen) == 248
    @test all(c -> c.levels == (0, 0, 0), chosen)                      # the model is in LTE
    grid = sample(chosen, model, (1400, 1402); spacing = 0.01, depth = 50, kw...)
    s = synthesize(spec, atoms, model, grid; kw..., molecules = true, dir = REF)
    theirs = rows("k9750.spec")
    shift = Float64(2.997925f18) / 2.997925e18           # Synspec writes λ with the speed of light in single precision
    @test length(s) == length(theirs) == 270
    @test maximum(abs.(s.λ .* shift .- first.(theirs))) < 1e-5
    @test all(isapprox.(s.H, last.(theirs); rtol = 3e-5))
    continuum = rows("k9750.cont")
    c = synthesize(spec, atoms, model, first.(continuum) ./ shift; kw..., molecules = true, dir = REF)
    @test all(isapprox.(c.H, last.(continuum); rtol = 3e-5))

    header = "TEFF   9750.  GRAVITY 4.00000 LTE\n"
    @test_throws ArgumentError read(IOBuffer(header), Kurucz)
    @test_throws ArgumentError read(IOBuffer("READ DECK6 1\n1 2 3 4 5 6 7\n"), Kurucz)
    @test_throws ArgumentError read(IOBuffer(header * "READ DECK6 2\n1 2 3 4 5 6 7\n"), Kurucz)
    @test_throws ArgumentError read(IOBuffer(header * "READ DECK6 1\n1 2 3\n"), Kurucz)
end

# Lines of Mg II between 1734 and 1739 Å in an NLTE model of a B star, which take the populations of their levels
@testset "Lines with NLTE populations against Synspec" begin
    dir = joinpath(REF, "nlte")
    spec, kw = read(joinpath(dir, "mg.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(dir, "mg.7"), Model)
    list = read(joinpath(dir, "mg.list"), LineList)
    rows(f) = [parse.(Float64, split(l)) for l in eachline(joinpath(dir, f))]
    theirs, continuum = rows("mg.spec"), rows("mg.cont")
    shift = Float64(2.997925f18) / 2.997925e18
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    function spectrum(; kw2...)
        picked = quiet(() -> select(list, spec, atoms, model, [1734.0, 1739.0]; depth = 34, kw..., dir = REF, kw2...))
        grid = sample(picked, model, (1734, 1739); spacing = 0.01, depth = 34, kw...)
        picked, synthesize(spec, atoms, model, grid; kw..., dir = REF)
    end

    chosen, s = spectrum()
    departing = filter(c -> c.levels[1] > 0, chosen)
    @test length(chosen) == 32 && length(departing) == 3
    @test all(c -> (c.line.atom, c.line.stage) == (12, 2), departing)
    for c in departing                                  # the levels are those of the ion that hold the energies
        ion, lower, upper = c.levels
        @test atoms.ions[ion].atom == 12 && atoms.ions[ion].nfirst <= lower < upper <= atoms.ions[ion].nlast
    end
    @test length(s) == length(theirs) == 506
    @test maximum(abs.(s.λ .* shift .- first.(theirs))) < 1e-5
    @test all(isapprox.(s.H, last.(theirs); rtol = 1e-5))
    c = synthesize(spec, atoms, model, first.(continuum) ./ shift; kw..., dir = REF)
    @test all(isapprox.(c.H, last.(continuum); rtol = 1e-5))

    lte, sₗ = spectrum(; nlte = false)
    @test all(c -> c.levels == (0, 0, 0), lte)
    @test !all(isapprox.(sₗ.H, last.(theirs); rtol = 0.1))         # the cores of the Mg II lines differ

    # at wavelengths of one's own a line reaches as far as its distance in wavelength, not in grid points as Synspec
    # counts it, so that points in the wings differ by up to 2.5%, but non-LTE changes the flux as it does on the grid
    direct(lines) = synthesize(spec, atoms, model, s.λ, lines; kw..., dir = REF).H
    @test s.λ == sₗ.λ
    @test all(isapprox.(direct(chosen) ./ direct(lte), s.H ./ sₗ.H; rtol = 5e-3))

    # one line alone: its emissivity over its opacity is its source function, and inverted populations add nothing
    line = first(departing)
    function alone(m)
        χ, η = zeros(1, length(m.dm)), zeros(1, length(m.dm))
        StellarAtmospheres.absorb!(χ, η, [constants().LIGHT / line.ν], [line], spec, atoms, m; kw..., dir = REF)
        vec(χ), vec(η)
    end
    χ, η = alone(model)
    source(id) = StellarAtmospheres.depart(line, behaviour(), atoms, view(model.popul, :, id), model.temp[id],
                                           model.elec[id])[2]
    @test all(>(0), χ) && η ./ χ ≈ source.(eachindex(model.dm))
    inverted = deepcopy(model)
    inverted.popul[line.levels[3], :] .*= 1e10
    @test all(iszero, first(alone(inverted)))
end

# Synspec takes the tables of detailed cross-sections of a level linearly, and as those of levels in equilibrium
@testset "Detailed cross-sections of Synspec" begin
    spec, kw = read(joinpath(REF, "iron", "toyiron.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    itr = findfirst(t -> !isline(t) && t.data.xsection isa Precomputed, atoms.transitions)
    ν = [8.0e15, 7.5e15]
    plain = StellarAtmospheres.tabulate(atoms, ν)
    table = StellarAtmospheres.adapt!(behaviour(), StellarAtmospheres.tabulate(atoms, ν), atoms)
    j = findfirst(==(itr), table.transitions)
    @test table.thermal[j] && !any(plain.thermal)
    x = (8.0e15 - 6.99693230e15) / (8.20225690e15 - 6.99693230e15)
    @test table.σ[1, j] ≈ 1e-18 * (3.942 + x * (10.51 - 3.942)) rtol = 2e-6
    @test plain.σ[1, j] ≈ absorb(atoms, itr, 8.0e15) != table.σ[1, j]
    corrected = StellarAtmospheres.adapt!(Corrected(), StellarAtmospheres.tabulate(atoms, ν), atoms)
    @test !any(corrected.thermal) && corrected.σ == plain.σ
end

# The continuum of the NLTE model of a B star, whose levels of H I and He II Synspec gives pseudo-continua of its own, in
# three windows and with a Balmer cut-off set
@testset "Pseudo-continua of Synspec" begin
    S = StellarAtmospheres
    dir = joinpath(REF, "nlte")
    spec, kw = read(joinpath(dir, "mg.5"), Spec)
    atoms = assemble(spec; dir = REF, kw...)
    model = read(joinpath(dir, "mg.7"), Model)
    rows(f) = [parse.(Float64, split(l)) for l in eachline(joinpath(dir, f))]
    shift = Float64(2.997925f18) / 2.997925e18
    for (file, extra) in (("windows.cont", (;)), ("cutbal.cont", (; νcutbalmer = 4600)))
        theirs = rows(file)
        c = synthesize(spec, atoms, model, first.(theirs) ./ shift; kw..., extra..., dir = REF)
        @test all(isapprox.(c.H, last.(theirs); rtol = 1e-5))
    end

    # at 4480 Å H I n = 2 loses the pseudo-continuum of the data file, and He II n = 4 gains one
    ν = [constants().LIGHT / 4480]
    plain, table = S.tabulate(atoms, ν), S.dissolve!(S.tabulate(atoms, ν), atoms)
    column(element, stage, n) = findfirst(table.transitions) do k
        level = atoms.levels[atoms.transitions[k].lower]
        (atoms.ions[level.ion].atom, atoms.ions[level.ion].iz, level.n) == (element, stage, n)
    end
    j, k = column(1, 1, 2), column(2, 2, 4)
    @test plain.σ[1, j] > 0 == table.σ[1, j]
    @test table.σ[1, k] > 0 == plain.σ[1, k]
    @test table.pseudo[k] && !plain.pseudo[k]
    he = column(2, 1, 1)                                                     # He I keeps those of the data file
    @test table.σ[:, he] == plain.σ[:, he] && table.pseudo[he] == plain.pseudo[he]

    # the high levels are found by their quantum number, or with the slip of Synspec by their place among all levels
    level = atoms.levels[atoms.transitions[table.transitions[k]].lower]
    place = atoms.transitions[table.transitions[k]].lower
    @test S.reach(Corrected(), level, place) == 3 && S.reach(Tlusty208(), level, place) == 2
    edge = level.E / constants().PLANCK
    @test S.cut(Corrected(), level, place) ≈ edge * (1 - (4 / 7)^2)
    @test S.cut(Tlusty208(), level, place) ≈ edge * (1 - (4 / 6)^2)
    @test S.cut(Corrected(), level, place; set = 4000) ≈ constants().LIGHT / 4000
end

# rotin's results for the spectrum of the Kurucz model and for a made-up spectrum of 50 Å, whose kernels change along it
@testset "Broadening against rotin" begin
    rows(f...) = [parse.(Float64, split(l)) for l in eachline(joinpath(REF, f...))]
    spectrum(r) = Spectrum(first.(r), last.(r))
    short, continuum = spectrum(rows("kurucz", "k9750.spec")), spectrum(rows("kurucz", "k9750.cont"))
    function agrees(s, name; skip = Int[])
        theirs = rows("rotin", name)
        @test length(s) == length(theirs)
        @test maximum(abs.(s.λ .- first.(theirs))) < 1e-7
        kept = setdiff(eachindex(theirs), skip)
        @test all(isapprox.(s.H[kept], last.(theirs)[kept]; rtol = 2e-8))
    end
    agrees(broaden(short; vsini = 50, vmac = 10, fwhm = 0.05, continuum), "all")
    agrees(broaden(short; fwhm = 0.1), "instrument")
    agrees(broaden(short; vsini = 30, fwhm = 0.1, spacing = :input), "input")
    λ = collect(1400.0:0.008:1450.0)
    wide = Spectrum(λ, [1e7 * (1 + (x - 1400) / 100) * (1 - 0.7 * exp(-((mod(x, 3.7) - 1.8) / 0.08)^2)) for x in λ])
    # at one point near the end the kernel of the macroturbulence reaches past it, where rotin reads beyond its arrays,
    # and the instrument spreads that error over its neighbours
    broadened = broaden(wide; vsini = 100, vmac = 20, fwhm = 0.2)
    agrees(broadened, "wide"; skip = collect(521:527))
    @test all(isapprox.(broadened.H, last.(rows("rotin", "wide")); rtol = 2e-4))

    @test broaden(short).H == short.H
    @test length(broaden(short; limits = (1400.5, 1401))) < length(short)
    behaviour(Corrected()) do
        flat = Spectrum(λ, fill(3.0, length(λ)))
        @test all(≈(3.0), broaden(flat; vsini = 100, vmac = 20, fwhm = 0.2).H)     # the kernels keep the flux
        @test broaden(short; fwhm = 0.1).H != short.H
        @test length(broaden(short; vsini = 20, spacing = 0.05)) == 41
    end
    @test_throws ArgumentError broaden(short; vsini = -1)
    @test_throws ArgumentError broaden(short; detail = 0)
    @test_throws ArgumentError broaden(short; vsini = 20, spacing = 0)
    @test_throws ArgumentError broaden(short; vsini = 20, spacing = :fine)
    @test_throws ArgumentError broaden(short; limits = (1500, 1600))
end

@testset "Molecular line list" begin
    four = """
        498.0000    606.00  -1.000    1000.000
        498.5000    112.00  -3.176  -10163.665
        498.6000    999.00  -3.406   10730.748
        498.7000    120.00  -2.693
        150.0000    108.00  -2.000     500.000
        """
    list = read(IOBuffer(four), MolecularLineList)
    # neither the molecule that is not known nor the record that is too short
    @test [l.molecule for l in list] == [8, 32, 4]
    @test list[1].λ ≈ 4981.39 rtol = 1e-6                       # in air beyond 200 nm
    @test list[3].λ == 1500
    @test list[2].E == 10163.665
    @test list[2].γ == (2.4e13 / 498.5^2, StellarAtmospheres.MOLECULAR_STARK, StellarAtmospheres.MOLECULAR_WAALS)
    @test all(iszero, list[2].pressure)
    @test sprint(show, list) == "MolecularLineList(3 lines)"

    seven = read(IOBuffer("498.5 112.0 -3.0 1000.0 9.0e7 3.0e-5 2.0e-7"), MolecularLineList)
    @test only(seven).γ == (9.0e7, 3.0e-5, 2.0e-7) && all(iszero, only(seven).pressure)
    nine = read(IOBuffer("499.0 822.0 -3.0 1000.0 9.0e7 0.07 0.5 0.05 0.6"), MolecularLineList)
    @test only(nine).γ == (9.0e7, 0, 0) && only(nine).pressure == (0.07, 0.5, 0.05, 0.6)

    both = merge(nine, list)
    @test length(both) == 4 && issorted(both; by = l -> l.λ)
    @test length(read(IOBuffer(four), MolecularLineList; λ = (4980, 4990))) == 2
    @test_throws ArgumentError read(IOBuffer("498.5 112.0 -3.0"), MolecularLineList)
end

@testset "Partition functions of molecules and Irwin's of atoms" begin
    irwin = read(joinpath(REF, "data", "irwin_bc.dat"), StellarAtmospheres.IrwinTable)
    synspec = StellarAtmospheres.remap(irwin, StellarAtmospheres.IRWIN_ROWS)
    # Synspec takes more molecules from the file than TLUSTY, and those of both alike
    @test length(synspec.molecule) > 3length(irwin.molecule)
    @test haskey(synspec.molecule, 34) && !haskey(irwin.molecule, 34)       # CaH
    @test all(synspec.molecule[j] == a for (j, a) in irwin.molecule if j != 30)
    # but TLUSTY gives VO the function of CrO
    @test StellarAtmospheres.partition(irwin, 30, 3000.0)[1] ≈ 119320 rtol = 1e-4
    @test StellarAtmospheres.partition(synspec, 30, 3000.0)[1] ≈ 41416 rtol = 1e-4
    behaviour(Corrected()) do
        @test StellarAtmospheres.partition(irwin, 30, 3000.0) == StellarAtmospheres.partition(synspec, 30, 3000.0)
    end

    exomol = read(joinpath(REF, "data", "EXOMOL"), ExomolTable)
    @test length(exomol) == 9 && !isempty(exomol) && isempty(ExomolTable())
    @test sprint(show, exomol) == "ExomolTable(9 molecules)"
    partition(j, T) = StellarAtmospheres.partition(exomol, synspec, j, T)
    T, U = exomol.T[34], exomol.U[34]
    k = findfirst(==(2839.0), T)
    @test partition(34, 2839.2) == U[k]                                    # the whole kelvins
    @test behaviour(() -> partition(34, 2839.2), Corrected()) ≈ 0.8U[k] + 0.2U[k+1]
    @test behaviour(() -> partition(34, last(T)), Corrected()) == last(U)
    # above its table it follows Irwin's
    ratio = StellarAtmospheres.partition(synspec, 34, 3500.0)[1] / StellarAtmospheres.partition(synspec, 34, 3000.0)[1]
    @test last(T) == 3000 && partition(34, 3500.0) ≈ last(U) * ratio
    @test partition(29, 3000.0) == 0                                       # no file of TiO here

    # the atoms of Synspec's lines have Irwin's partition functions below 16000 K
    plain = StellarAtmospheres.ionize(12, 3, 1.0e4, 1.8e16)
    taken = StellarAtmospheres.ionize(12, 3, 1.0e4, 1.8e16; table = irwin)
    @test taken != plain
    @test taken ≈ plain rtol = 0.05
    @test StellarAtmospheres.ionize(12, 3, 2.0e4, 1.8e16; table = irwin) ==
          StellarAtmospheres.ionize(12, 3, 2.0e4, 1.8e16)
end

# The spectrum that Synspec computes between 5000 and 5001 Å, in vacuum, for the cool model of the tests with molecules,
# with excerpts of its line lists
@testset "Spectrum with molecules against Synspec" begin
    spec, kw = read(joinpath(REF, "molecules", "cool.5"), Spec)
    kw = (; kw..., dir = REF, depth = 50, spacing = 0.01)
    model = read(joinpath(REF, "molecules", "cool.7"), Model)
    atoms = assemble(spec; kw...)
    lines = read(joinpath(REF, "molecules", "spectrum.list"), LineList)
    bands = read(joinpath(REF, "molecules", "spectrum.molecules"), MolecularLineList)
    rows = [parse.(Float64, split(line)) for line in eachline(joinpath(REF, "molecules", "spectrum.spec"))
            if !startswith(line, "#")]
    λ, H, broadened = getindex.(rows, 1), getindex.(rows, 2), getindex.(rows, 3)

    # the equilibrium of Synspec, at the top, the standard depth and a hotter one
    gas = Gas(spec, model; kw...)
    @test sprint(show, gas) == "Gas($(count(gas.molecular)) of 70 depths with molecules)"
    for (id, ne, ρ, h2, ch, oh, mgh, cah) in
        ((1, 1.2538055569e9, 4.3234307168e-10, 1.5627680900e12, 2.8555031344e2, 5.4946380337e8, 1.3150492155,
          3.1855853128e-1),
         (50, 5.8149561029e12, 5.3254124772e-6, 7.6870948507e17, 3.5090140062e9, 1.3851239282e14, 1.8160713297e7,
          1.7336745815e7),
         (61, 9.2893591149e14, 3.0583316044e-6, 1.4040630749e15, 3.0027240794e11, 1.2472516282e12, 2.1009926342e4,
          5.1889343695e2))
        @test gas.model.elec[id] ≈ ne rtol = 1e-5
        @test gas.model.dens[id] ≈ ρ rtol = 1e-5
        @test [gas.h2[id], gas.ch[id], gas.oh[id]] ≈ [h2, ch, oh] rtol = 1e-4
        @test [gas.molecules[32, id], gas.molecules[34, id]] ≈ [mgh, cah] rtol = 1e-4
    end

    s = synthesize(spec, atoms, model, (5000, 5001), lines; bands, kw...)
    @test length(s) == length(λ)
    @test all(isapprox.(s.λ, λ; rtol = 1e-7))                   # the file has another speed of light
    @test all(isapprox.(s.H, H; rtol = 3e-4))

    # broadening by H₂ and helium, as lists of nine fields have it
    nine = IOBuffer(join((line * "  1.0e8  70.0  0.5  5000.0  0.8"
                          for line in eachline(joinpath(REF, "molecules", "spectrum.molecules"))), '\n'))
    wide = synthesize(spec, atoms, model, (5000, 5001), lines; bands = read(nine, MolecularLineList), gas, kw...)
    @test all(isapprox.(wide.H, broadened; rtol = 3e-4))
    @test maximum(abs.(wide.H ./ s.H .- 1)) > 0.01

    # the lines of molecules lower the flux
    atomic = synthesize(spec, atoms, model, (5000, 5001), lines; gas, kw...)
    @test all(s.H .<= atomic.H .* (1 + 1e-12)) && minimum(s.H ./ atomic.H) < 0.9

    # the choice of the lines, once or with the synthesis
    chosen = select(bands, spec, atoms, model, [5000, 5001]; gas, kw...)
    @test 0 < length(chosen) < length(bands) && all(isbits, chosen)
    @test select(chosen, spec, atoms, model, [5000, 5001]) === chosen
    @test isempty(select(nothing, spec, atoms, model, [5000, 5001]))
    grid = sample(select(lines, spec, atoms, model, [5000, 5001]; gas, kw...), model, (5000, 5001); kw...)
    @test synthesize(spec, atoms, model, grid; bands = chosen, gas, kw...).H ≈ s.H rtol = 1e-12

    @test_throws "molecules = true" select(bands, spec, atoms, model, [5000, 5001]; kw..., molecules = false)
    mktempdir() do dir
        @test_throws ArgumentError Gas(spec, model; kw..., dir)
    end
    @test_throws DimensionMismatch Synthesis(ones(30))

    @testset "corrected behaviour" begin
        fixed = behaviour(Corrected()) do
            synthesize(spec, atoms, model, (5000, 5001), lines; bands, kw...)
        end
        @test all(isfinite, fixed.H) && all(>(0), fixed.H)
    end
end

@testset "Koester's tables of Lyα and Lyβ" begin
    # reference/data/dkdata has synthetic tables in the format of D. Koester's, with numbers of our own;
    # reference302/lyman has the values of the routines of TLUSTY 3.02 and the spectra of SYNSPEC 2.01 on them, and
    # reference302/cwd/lyman.7 the model that 3.02 converges to with them (IHYDDK = 1, CHMAX = 1e-6)
    folder = joinpath(REF, "data", "dkdata")
    theirs(f) = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "reference302", "lyman", f))]
    spec, kw = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
    newer = read(joinpath(@__DIR__, "reference302", "cwd", "lyman.7"), Model)
    largest(m, f) = maximum(abs.(getfield(m, f) ./ getfield(newer, f) .- 1))

    @testset "keyword" begin
        @test parse(Keywords, "IHYDDK=1") == (lymanprofile = :koester,)
        @test parse(Keywords, "IHYDDK=0") == (lymanprofile = nothing,)
        @test_throws "lymanprofile = :voigt" assemble(spec; dir = REF, kw..., lymanprofile = :voigt)
    end

    @testset "values of TLUSTY 3.02" begin
        t = read(joinpath(folder, "ly_alpha_hp2026.tab"), PerturberTable)
        @test t.density == [15, 17, 18.5, 18, 20] && t.T[1] == [3000, 6000, 12000, 40000]
        @test size(t.P[1]) == (length(t.λ[1]), 4) && length(t.λ[1]) < length(t.λ[2])
        # DKPROF takes the densities as they are, the corrected behaviour in order
        released = behaviour(() -> (select(LymanTable, folder, 2), select(LymanTable, folder, 3)), Tlusty302())
        sorted = behaviour(() -> select(LymanTable, folder, 2), Corrected())
        @test released[1].proton.density == t.density && sorted.proton.density == sort(t.density)
        for (upper, λ, T, ne, np, nh, nh2, σ) in theirs("profiles.txt")
            @test StellarAtmospheres.consult(released[Int(upper)-1], λ, T, (; ne, np, nh, nh2)) ≈ σ rtol = 1e-12
        end
        at(table, np) = StellarAtmospheres.consult(table, 1250.0, 9000.0, (; ne = 1e18, np, nh = 1e16, nh2 = 0.0))
        @test at(sorted, 1e16) ≈ at(released[1], 1e16) rtol = 1e-12
        @test !isapprox(at(sorted, 10^18.2), at(released[1], 10^18.2); rtol = 1e-3)
        @test StellarAtmospheres.consult(released[1].neutral, 1600.0, 1e4, 1e17) == Float32(1e-40)
        @test sprint(show, t) == "PerturberTable(5 densities)" && sprint(show, released[1]) == "LymanTable(1→2)"
        # a record may run over several lines, as the temperatures do in Koester's tables: here one value a line
        preamble, body = split(read(joinpath(folder, "ly_alpha_hp2026.tab"), String), "END\n")
        count, values = split(body, '\n'; limit = 2)
        wrapped = mktemp() do path, io
            write(io, preamble, "END\n", count, '\n', join(split(values), '\n'))
            close(io)
            read(path, PerturberTable)
        end
        @test all(getfield(wrapped, f) == getfield(t, f) for f in fieldnames(PerturberTable))
    end

    @testset "lines and far wings" begin
        atoms = assemble(spec; dir = REF, kw..., lymanprofile = :koester)
        lines = [t for t in atoms.transitions if t.profile isa Quasimolecular]
        @test [(atoms.levels[t.lower].n, atoms.levels[t.upper].n) for t in lines] == [(1, 2), (1, 3)]
        cross = tabulate(atoms, sample(spec, atoms; kw...))
        @test length(cross.wings) == 2 && all(w -> w.table isa LymanTable, cross.wings)
        bare = StellarAtmospheres.flank(cross, empty(cross.wings))
        with, without = (StellarAtmospheres.opacify(atoms, c, newer)[1] for c in (cross, bare))
        within = [all(w -> w.low <= ν <= w.high, cross.wings) for ν in cross.ν]
        @test any(within) && !all(within)
        @test with[within, :] == without[within, :] && all(with .>= without) && any(with .> without)
        stark = StellarAtmospheres.hydrogenic(spec, atoms, newer; kw..., dir = REF, lymanprofile = :koester)
        @test sprint(show, only(stark)) == "LymanLines(H I)"
    end

    @testset "white dwarf against TLUSTY 3.02" begin
        # approximate profiles for the other lines: 3.02 takes Stark tables for them, which REF does not have whole
        function chain(lymanprofile)
            options = (; kw..., hydrogenprofile = nothing, lymanprofile)
            atoms = assemble(spec; dir = REF, options...)
            freq = sample(spec, atoms; options...)
            abund = compose(spec; dir = REF, options...)
            start = solve(spec, atoms, abund, freq; options...)
            converge(Rybicki(), spec, atoms, abund, start, freq; options..., Δmax = 1e-6)
        end
        c = behaviour(() -> chain(:koester), Tlusty302())
        @test c.converged && largest(c.model, :temp) < 3e-3 && largest(c.model, :elec) < 3e-2
        @test largest(behaviour(() -> chain(nothing), Tlusty302()).model, :temp) > 0.1
        @test behaviour(() -> chain(:koester), Corrected()).converged
    end

    @testset "spectra of SYNSPEC 2.01" begin
        # SYNSPEC had three lines, far off or at the middle of the window, which set the intervals of its continuum. It
        # ends these spectra at the last point of each file, short of the end it was asked for.
        function departure(name, lines, from, b; options...)
            rows = theirs(name * ".spec")
            λ, H = first.(rows), last.(rows)
            list = read(joinpath(@__DIR__, "reference302", "lyman", lines * ".lines"), LineList)
            s = behaviour(b) do
                o = (; kw..., options..., dir = REF)
                atoms = assemble(spec; o...)
                chosen = select(list, spec, atoms, newer, [from, λ[end]]; depth = 50, strength = 1e-30, o...)
                grid = sample(chosen, newer, (from, λ[end]); spacing = 0.5, depth = 50, o...)
                synthesize(spec, atoms, newer, grid; o...)
            end
            same = length(s.λ) == length(λ) && maximum(abs.(s.λ .- λ)) < 1e-4
            same, same ? maximum(abs.(s.H ./ H .- 1)) : Inf
        end
        koester = (; lymanprofile = :koester)
        for (name, from) in (("alpha", 1100.0), ("beta", 960.0))
            same, worst = departure(name, name, from, Tlusty302(); koester...)
            @test same
            @test worst < 1e-3
            @test departure(name, name, from, Tlusty302())[2] > 0.5
        end
        @test departure("alone", "alpha", 1100.0, Tlusty302(); koester..., hydrogenprofile = nothing)[2] < 3e-3
        # Synspec 54 scales the spacing of the points with the wavelength, which SYNSPEC 2.01 does not
        @test !departure("alpha", "alpha", 1100.0, Tlusty208(); koester...)[1]
        @test !departure("alpha", "alpha", 1100.0, Corrected(); koester...)[1]
    end
end

@testset "Allard's quasi-molecular satellites" begin
    # reference/data/l?quasi.dat are synthetic tables in the format of N. Allard's, with numbers of our own;
    # reference302/satellites has the values of ALLARD of TLUSTY 3.02 and the spectra of SYNSPEC 2.01 on them, and
    # reference302/cwd/satellites.7 the model that 3.02 converges to with them (IQUASI = 2, NUNBET = 1, IHYDPR = 0,
    # CHMAX = 1e-6)
    data = joinpath(REF, "data")
    theirs(f) = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "reference302", "satellites", f))]
    spec, kw = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
    newer = read(joinpath(@__DIR__, "reference302", "cwd", "satellites.7"), Model)
    largest(m, f) = maximum(abs.(getfield(m, f) ./ getfield(newer, f) .- 1))
    perturbed(atoms) = [t for t in atoms.transitions if t.profile isa StellarAtmospheres.Perturbed]
    levels(atoms, t) = (atoms.levels[t.lower].n, atoms.levels[t.upper].n)

    @testset "values of TLUSTY 3.02" begin
        tables = [StellarAtmospheres.select(SatelliteTable, data, m) for m in 2:4]
        @test sprint(show, tables[1]) == "SatelliteTable(1→2, 119 wavelengths)"
        for (m, λ, nh, np, σ) in theirs("profiles.txt")
            @test StellarAtmospheres.consult(tables[Int(m)-1], λ, nh, np) ≈ σ rtol = 1e-12
        end
        # SYNSPEC 2.01 has the wing of Lyα go on beyond its table
        at(t, λ; tail = true) = StellarAtmospheres.consult(t, λ, 1e17, 1e16; tail)
        @test at(tables[1], 1800) ≈ at(tables[1], 1727) * ((1800 - 1215.67) / (1727 - 1215.67))^-2.5
        @test at(tables[1], 1800; tail = false) == 0 && at(tables[2], 1400) == 0
    end

    @testset "keyword" begin
        @test parse(Keywords, "IQUASI=1") == (satellites = :lyα,)
        @test parse(Keywords, "IQUASI=2") == (satellites = :lyβ,)
        @test parse(Keywords, "IQUASI=0") == (satellites = nothing,)
        @test_throws "satellites = :lyδ" assemble(spec; dir = REF, kw..., satellites = :lyδ)
    end

    @testset "lines and far wings" begin
        options = (; kw..., dir = REF, satellites = :lyγ)
        released = behaviour(() -> assemble(spec; options...), Tlusty302())
        atoms = behaviour(() -> assemble(spec; options...), Corrected())
        # 3.02 weighs the satellites of Lyβ with the populations of Lyα and has none of Lyγ
        @test [levels(released, t) => length(t.profile.tables) for t in perturbed(released)] == [(1, 2) => 2, (1, 3) => 0]
        @test [levels(atoms, t) => length(t.profile.tables) for t in perturbed(atoms)] ==
              [(1, 2) => 1, (1, 3) => 1, (1, 4) => 1]
        # Koester's tables have their own, to which 3.02 adds these
        koester = (; options..., lymanprofile = :koester)
        @test length(perturbed(behaviour(() -> assemble(spec; koester...), Corrected()))) == 1
        @test length(perturbed(behaviour(() -> assemble(spec; koester...), Tlusty302()))) == 2
        behaviour(Tlusty302()) do
            cross = tabulate(released, sample(spec, released; kw...))
            own = filter(w -> w.table isa Vector{SatelliteTable}, cross.wings)
            @test length(own) == 1
            bare = StellarAtmospheres.flank(cross, setdiff(cross.wings, own))
            with, without = (StellarAtmospheres.opacify(released, c, newer)[1] for c in (cross, bare))
            window = 911 .<= StellarAtmospheres.TABLE_LIGHT ./ cross.ν .<= 1727
            @test all(with .>= without) && with[.!window, :] == without[.!window, :]
            @test any(with[window, :] .> without[window, :])
        end
    end

    @testset "white dwarf against TLUSTY 3.02" begin
        function chain(satellites)
            options = (; kw..., hydrogenprofile = nothing, satellites)
            atoms = assemble(spec; dir = REF, options...)
            freq = sample(spec, atoms; options...)
            abund = compose(spec; dir = REF, options...)
            start = solve(spec, atoms, abund, freq; options...)
            converge(Rybicki(), spec, atoms, abund, start, freq; options..., Δmax = 1e-6)
        end
        c = behaviour(() -> chain(:lyβ), Tlusty302())
        @test c.converged && largest(c.model, :temp) < 2e-4 && largest(c.model, :elec) < 2e-3
        @test largest(behaviour(() -> chain(nothing), Tlusty302()).model, :temp) > 2e-2
        # the corrected model settles to 1e-4, where its deepest depth swings
        @test behaviour(() -> chain(:lyβ), Corrected()).history[end].temperature < 2e-4
    end

    @testset "spectra of SYNSPEC 2.01" begin
        function departure(name, lines, from; options...)
            rows = theirs(name * ".spec")
            λ, H = first.(rows), last.(rows)
            list = read(joinpath(@__DIR__, "reference302", "satellites", lines * ".lines"), LineList)
            s = behaviour(Tlusty302()) do
                o = (; kw..., options..., dir = REF)
                atoms = assemble(spec; o...)
                chosen = select(list, spec, atoms, newer, [from, λ[end]]; depth = 50, strength = 1e-30, o...)
                grid = sample(chosen, newer, (from, λ[end]); spacing = 0.5, depth = 50, o...)
                synthesize(spec, atoms, newer, grid; o...)
            end
            same = length(s.λ) == length(λ) && maximum(abs.(s.λ .- λ)) < 1e-4
            same ? maximum(abs.(s.H ./ H .- 1)) : Inf
        end
        @test departure("alpha", "alpha", 1150.0; satellites = :lyγ) < 2e-3
        @test departure("beta", "beta", 960.0; satellites = :lyγ) < 2e-3
        # without a Stark table the profile of a line ends before its satellites do
        @test departure("alone", "alpha", 1150.0; satellites = :lyγ, hydrogenprofile = nothing) < 2e-3
        @test departure("alpha", "alpha", 1150.0) > 0.5
    end

    @testset "Stark wings that satellites halve" begin
        options = (; kw..., dir = REF)
        h = only(StellarAtmospheres.hydrogenic(spec, assemble(spec; options...), newer; options...))
        line(satellites) = StellarAtmospheres.absorb!(zeros(2), zeros(2), [1218.0, 1230.0], h, [(1, 2)], 30; satellites)
        # of a table: SYNSPEC 2.01 adds the satellites to the whole of it
        corrected = behaviour(() -> line(1), Corrected())
        @test all(corrected .> 0) && behaviour(() -> line(2), Corrected()) ≈ corrected ./ 2
        @test behaviour(() -> line(2), Tlusty302()) == behaviour(() -> line(1), Tlusty302())
        # of the approximate profile of a line that does not vary with depth, on a grid of opacity sampling
        lyα = (; ν₀ = 2.466e15, f = 0.4162, n = 1, m = 2, z = 1)
        wing(more) = StellarAtmospheres.wings(StellarAtmospheres.Stark(), [2.0e15], 1.0e11, lyα,
                                              (; ne = 1e17, crossover = Ref(0.0), σ = 1.0, more...))
        @test only(wing((;))) > 0 && wing((; share = 0.5)) ≈ wing((;)) ./ 2
    end

    @testset "beyond the Stark profiles" begin
        options = (; kw..., dir = REF, hydrogenprofile = nothing)
        atoms = assemble(spec; options...)
        lines(; more...) = only(StellarAtmospheres.hydrogenic(spec, atoms, newer; options..., more...))
        opacity(h, λ) = StellarAtmospheres.absorb!(zeros(1, length(newer.dm)), zeros(1, length(newer.dm)), [λ], h)[1]
        allard = lines(; satellites = :lyα)
        @test sprint(show, allard) == "SatelliteLines(H I, 1 with satellites)"
        @test (1, 2) in StellarAtmospheres.select(allard, 1600, 1650).satellites
        @test !((1, 2) in StellarAtmospheres.select(allard, 1600, 1650).lines)
        @test all(opacity(allard, 1600.0) .> 0)
        # Koester's tables are not cut where the Stark profiles that they replace are
        koester = lines(; lymanprofile = :koester)
        @test (1, 2) in StellarAtmospheres.select(koester, 1600, 1650)
        both = lines(; lymanprofile = :koester, satellites = :lyα)
        @test opacity(both, 1400.0) == opacity(koester, 1400.0)
        behaviour(Tlusty302()) do
            @test all(opacity(both, 1400.0) .>= opacity(koester, 1400.0))
            @test any(opacity(both, 1400.0) .> opacity(koester, 1400.0))
        end
    end
end
