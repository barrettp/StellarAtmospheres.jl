using StellarAtmospheres
using StellarAtmospheres: Deck, listvalues, takerecord!, fortranE, fortranparse
using Test
using PhysicalConstants

const REF = joinpath(@__DIR__, "reference")

# the reference results come from TLUSTY, which has its own values of the physical constants
constants!(tlusty())

@testset "Constants" begin
    K, T = Constants(), tlusty()
    @test constants() == T && K != T
    @test constants(() -> constants(), K) == K && constants() == T      # a scoped change is undone
    @test_throws ErrorException constants(() -> error("fails"), K)
    @test constants() == T
    @test Constants(K; PLANCK = 1.0).PLANCK == 1.0 && Constants(K; PLANCK = 1.0).BOLTZMANN == K.BOLTZMANN
    for f in fieldnames(Constants)       # the Fortran values are rounded: they agree with CODATA to 5e-4
        @test getfield(T, f) ≈ getfield(K, f) rtol = 5e-4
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

@testset "StellarAtmospheres.jl" begin

    @testset "list-directed values" begin
        @test listvalues("  35000. 4.0        ! TEFF, GRAV") == ["35000.", "4.0"]
        @test listvalues("   1     0     9      0    100      0    ' H 1' './data/h1.dat'") ==
              ["1", "0", "9", "0", "100", "0", " H 1", "./data/h1.dat"]
        @test listvalues("''") == [""]
        @test listvalues("'  ' x, y") == ["  ", "x", "y"]
        d = Deck(IOBuffer("* comment\n! another\n1 2\n\n3\n4 5 6\n"))
        @test take!(d, 3) == ["1", "2", "3"]          # skips the blank record, spans two records
        @test take!(d, 2) == ["4", "5"]               # the rest of the record is discarded
        @test_throws EOFError take!(d, 1)
    end

    @testset "Options" begin
        o = Options()
        @test length(StellarAtmospheres.OPTION_NAMES) == 236
        @test (o.ifryb, o.ibc, o.djmax, o.nlambd, o.hmix0) == (0, 3, 1e-3, 2, -1.0)
        o2 = parse(Options, "IFRYB=1,IFMOL=1,IHYDPR=2\nIPRINT=3, ITEK=40 IACC=40\nTAUDIV=1.e-2 CHMAX=1.D-5")
        @test (o2.ifryb, o2.ifmol, o2.ihydpr, o2.itek, o2.iacc) == (1, 1, 2, 40, 40)
        @test o2.taudiv == 1e-2 && o2.chmax == 1e-5
        @test o2.iprinp == Options().iprinp                      # IPRINT is not a keyword; it is skipped with its value
        @test parse(Options, "") == Options()
        @test with(o2, iacc = 7).iacc == 7 && o2.iacc == 40       # `with` copies
        @test_throws ArgumentError with(o, nonsense = 1)
        @test_throws ArgumentError parse(Options, "IFRYB=1.5")
        @test sprint(show, o2) == "Options(solver = SolverOptions(rybicki = 1, Δmax = 1.0e-5, τdiv = 0.01, ngstart = 40, kantorovich = 40), " *
                                  "state = StateOptions(molecules = 1), lines = LinesOptions(hydrogenprofile = 2))"
    end

    @testset "Options groups and names" begin
        o = Options()
        @test fieldnames(Options) == StellarAtmospheres.OPTION_GROUPS && length(StellarAtmospheres.OPTION_GROUPS) == 16
        @test sum(g -> fieldcount(fieldtype(Options, g)), fieldnames(Options)) == 236
        # a Julia name, its Fortran keyword and the group path give the same value
        p = Options(ifryb = 1, ngstart = 40, τ₁ = 1e-8, nμ = 5)
        @test p.rybicki == p.ifryb == p.solver.rybicki == 1
        @test p.ngstart == p.iacc == 40 && p.τ₁ == p.taufir == 1e-8 && p.nμ == p.nmu == 5
        @test p.τₙ == o.taulas == 316.0 && o.grey.τₙ == 316.0
        @test p.grey isa GreyOptions && p.transfer isa TransferOptions && p.legacy isa LegacyOptions
        # replacing a group, and then single options on top of it
        q = Options(solver = SolverOptions(rybicki = 2, ngstart = 9), iacd = 3)
        @test (q.rybicki, q.ngstart, q.ngstep) == (2, 9, 3)
        @test with(q.solver, rybicki = 0).rybicki == 0 && q.rybicki == 2
        @test with(q, solver = SolverOptions()).rybicki == 0
        @test_throws ArgumentError Options(solver = 1)
        @test_throws ArgumentError Options(nonsense = 1)
        @test_throws ArgumentError p.nonsense
        @test (hash(Options()) == hash(Options())) && Options(tfloor = 0.0) == Options(tfloor = -0.0)
        # types
        @test StellarAtmospheres.optiontype(:τ₁) === Float64 && StellarAtmospheres.optiontype(:ifryb) === Int
        @test propertynames(o) ⊇ (:solver, :rybicki, :ifryb, :τ₁)
        # every keyword and every Julia name is registered, and the defaults do not depend on the name used
        idx = StellarAtmospheres.OPTION_INDEX
        @test all(n -> haskey(idx, n), StellarAtmospheres.OPTION_NAMES)
        @test all(n -> getproperty(o, n) == getfield(getfield(o, idx[n][1]), idx[n][2]), keys(idx))
        @test all(n -> Base.isidentifier(string(n)), keys(idx))
    end

    @testset "resolve" begin
        r = resolve(Options(iacc = 3, frlmax = 0.0, cnu1 = 6.0); lte = true, ltgrey = true, teff = 20000.0)
        @test r.options.iacc == 7
        @test r.options.iflev == 1 && r.options.ispodf == 0
        @test r.options.frlmax == max(1e11 * 6.0 * 20000.0, 3.288e15)
        @test r.options.cfrmax == 2.0
        @test resolve(Options(frcmax = 2.0, frcmin = 3.0); lte = false, ltgrey = false).options.frcmax == 2e15
        @test resolve(Options(frcmin = 3.0); lte = false, ltgrey = false).options.frcmin == 3e13
        # molecular and H2 opacity sources are switched off above 15000 K
        hot = resolve(Options(); lte = true, ltgrey = true, teff = 35000.0)
        cool = resolve(Options(); lte = true, ltgrey = true, teff = 10000.0)
        @test (hot.iopadd, cool.iopadd) == (4, 13)
        @test hot.options.ioph2m == 0 && cool.options.ioph2m == 1
        # lambda-iteration schedule
        @test resolve(Options(niter = 20, nlambd = 4); lte = false, ltgrey = false).nitlam == fill(4, 21)
        @test resolve(Options(niter = 20, nlambd = 4); lte = true, ltgrey = true).nitlam == fill(1, 21)
        neg = resolve(Options(niter = 15, nlambd = -3); lte = false, ltgrey = false).nitlam
        @test neg[1:12] == fill(3, 12) && neg[13:16] == fill(2, 4)
        # mixing-length constants
        @test (resolve(Options(mltype = 2); lte = true, ltgrey = true).aconml, resolve(Options(); lte = true, ltgrey = true).aconml) == (1.0, 1 / 8)
        # disks: the vertical-structure equation is added unless the Rybicki scheme is used
        dk = resolve(Options(); lte = true, ltgrey = true, disk = true)
        @test (dk.options.inzd, dk.options.inse) == (4, 5)
        @test resolve(Options(ifryb = 1); lte = true, ltgrey = true, disk = true).options.inzd == 0
    end

    @testset "Spec: hhe35 (H-He O star)" begin
        for name in ("hhe35lt", "hhe35nc", "hhe35nl")
            s = read(joinpath(REF, "hhe", name * ".5"), Spec)
            @test s.object == Star(35000.0, 4.0)
            @test s.nfread == 50
            @test s.keywordfile == "" && s.options == Options()
            @test [a.mode for a in s.abundances] == [2, 2, 0, 0, 0, 1, 1, 1]
            @test length(s.ions) == 6 - 1 && count(i -> i.ilast == 0, s.ions) == 3
            @test gravity(s.object) ≈ 1.0e4 rtol = 1e-6
        end
        lt, nc, nl = (read(joinpath(REF, "hhe", n * ".5"), Spec) for n in ("hhe35lt", "hhe35nc", "hhe35nl"))
        @test (lt.lte, lt.ltgrey) == (true, true)
        @test (nc.lte, nc.ltgrey) == (false, false)
        # the lines step differs from the continuum step only in ILVLIN
        @test [i.ilvlin for i in nc.ions if i.ilast == 0] == [100, 100, 100]
        @test [i.ilvlin for i in nl.ions if i.ilast == 0] == [0, 0, 0]
        # level numbering and ion parameters, as printed by TLUSTY (.6 file, "EXPLICIT IONS INCLUDED")
        @test [(l.label, l.nfirst, l.nlast, l.nnext, l.iz, l.iupsum, l.icup) for l in levels(nl)] ==
              [(" H 1", 1, 9, 10, 1, -100, 16), ("He 1", 11, 24, 25, 1, 0, 16), ("He 2", 25, 38, 39, 2, 0, 32)]
        @test resolve(nl).iopadd == 4                       # "iopadd" line of the .6 file
    end

    @testset "Spec: white dwarf with keyword file" begin
        s = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
        @test s.object == Star(10000.0, 8.0) && s.nfread == 200
        @test s.keywordfile == "cwd.flag"
        @test (s.options.ifryb, s.options.ifmol, s.options.ihydpr, s.options.itek, s.options.iacc) == (1, 1, 2, 40, 40)
        @test s.options.hmix0 == 0.6 && s.options.mltype == 2 && s.options.taudiv == 1e-2
        @test [(l.nfirst, l.nlast, l.nnext) for l in levels(s)] == [(1, 16, 17)]
        @test resolve(s).iopadd == 13
        @test_throws ArgumentError read(joinpath(REF, "cwd", "t100g80l.5"), Spec; dir = REF)  # keyword file not found
    end

    @testset "Spec: accretion disk" begin
        s = read(joinpath(REF, "disk", "d1lt.5"), Spec)
        @test s.object == Disk(0.8, 1e-9, 0.01, 2.0)
        @test s.options.alphav == 0.3 && s.options.dm1 == 3e-4
        @test resolve(s).iopadd == 13                       # Teff is unknown (0) when NSTPAR runs for a disk
    end

    @testset "Spec: B star with ODF iron data" begin
        s = read(joinpath(REF, "bstar", "BGA20000g400v2a.5"), Spec)
        @test s.object == Star(20000.0, 4.0) && s.nfread == 2000
        @test length(s.abundances) == 30
        @test count(i -> i.ilast == 0, s.ions) == 35
        odf = [i for i in s.ions if i.extra isa ODFSpec]
        @test [i.label for i in odf] == ["Fe 2", "Fe 3", "Fe 4", "Fe 5"]
        @test odf[1].extra == ODFSpec(0, 0, "data/gf2601.gam", "data/gf2601.lin", "data/fe2p_14+11lev.rap")
        @test (s.options.nd, s.options.ispodf, s.options.niter, s.options.nlambd) == (50, 1, 0, 3)
        @test resolve(s).nitlam == [3]
    end

    @testset "Model files" begin
        @test fortranE(1.0, 15, 6) == "   1.000000E+00"
        @test fortranE(-2.5e-7, 13, 6) == "-2.500000E-07"
        @test fortranE(0.0, 13, 6) == " 0.000000E+00"
        @test fortranE(1.5e100, 15, 6) == "   1.500000+100"
        @test fortranparse("1.500000+100") == 1.5e100 && fortranparse("2.0E-03") == 2e-3
        for (file, disk) in (("hhe35nl.7", false), ("d1nl.7", true), ("t100g80l.7", false))
            path = joinpath(REF, "models", file)
            m = read(path, Model; disk)
            @test write(IOBuffer(), m) == filesize(path)
            io = IOBuffer(); write(io, m)
            @test String(take!(io)) == read(path, String)           # byte-identical round trip
        end
        h = read(joinpath(REF, "models", "hhe35nl.7"), Model)
        @test (ndepth(h), nlevel(h)) == (70, 39) && !hasmolecules(h) && !isdisk(h)
        d = read(joinpath(REF, "models", "d1nl.7"), Model; disk = true)
        @test (ndepth(d), nlevel(d)) == (70, 39) && isdisk(d)
        w = read(joinpath(REF, "models", "t100g80l.7"), Model)
        @test (ndepth(w), nlevel(w)) == (70, 17) && hasmolecules(w)
        @test_throws DimensionMismatch Model([1.0, 2.0], [1.0], [1.0, 2.0], [1.0, 2.0])
        lte = Model(h.dm, h.temp, h.elec, h.dens)
        @test nlevel(lte) == 0 && startswith(let io = IOBuffer(); write(io, lte); String(take!(io)); end, "   70    3\n")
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
    @test length(a.levels) == 3 && a.levels[2] == LevelData(1.5, 3.0, 2, " lev2 ", 0, 0.0, 0)
    @test length(a.continuum) == 3
    c1, c2, c3 = a.continuum
    @test (c1.lower, c1.upper, c1.mode, c1.ifancy, c1.ifrq0, c1.ifrq1) == (1, 4, 5, 2, 1, 3)
    @test c1.threshold == 2.6e15 && c1.cross == FitCrossSection(1.0, 2.0, 3.0, 4.0)
    @test c2.cross == TabulatedCrossSection([0.1, 0.2, 0.3], [1.0, 2.0, 3.0])
    @test c2.collisions == [CollisionTable(1, [1000.0, 2000.0], [1e-9, 2e-9])]
    @test c3.osc == 9.825e-20 && c3.cross === nothing         # an exponent without letter, as Fortran accepts
    @test length(a.lines) == 7
    l1, l2, l3, l4, l5, l6, l7 = a.lines
    @test l1.profile == LineProfile(true, 1, 3, 4.55, 0.0, Damping(-9.0, -1.5, 0.3, 0.0, 1.0), nothing)
    @test l2.profile.grid == ([0.0, 3.0], [1.0, 1.0]) && l2.profile.damping === nothing
    @test l3.superline == Superline((3, 3, 5), (1.5, 15.0, 15.0), 3) && l3.profile === nothing
    @test (l4.mode, l4.frequency) == (3, 2.997925e18 / 1215.67)
    @test l5.profile === nothing && l5.superline === nothing
    @test l7.mode == 0 && length(l7.collisions) == 1 && l7.collisions[1].rate == [1e-5, 2e-5]
    @test a.bands == ([1000.0, 2000.0], [500.0]) && isempty(a.trailer)
    # without a limit on the levels nothing is skipped
    all_ = read(IOBuffer(synthetic), AtomicData)
    @test (length(all_.levels), length(all_.continuum), length(all_.lines)) == (4, 4, 9)
    # repeated ODF line records are dropped when ODFs are used
    @test length(read(IOBuffer(synthetic), AtomicData; nlevels = 3, ispodf = 1).lines) == 6

    # level conventions
    @test levelenergy(LevelData(0.0, 0.0, 0, "", 0, 0.0, 0), 2, 1) ≈ constants().EH / 4
    @test levelenergy(LevelData(0.0, 0.0, 0, "", 0, 0.0, 0), 1, 2) ≈ 4constants().EH
    @test levelenergy(LevelData(13.6, 2.0, 1, "", 0, 0.0, 0), 1, 1) ≈ 13.6 * 1.6018e-12
    @test levelenergy(LevelData(109737.0, 2.0, 1, "", 0, 0.0, 0), 1, 1) ≈ 109737.0 * 1.9857e-16
    @test levelenergy(LevelData(3.288e15, 2.0, 1, "", 0, 0.0, 0), 1, 1) ≈ constants().PLANCK * 3.288e15
    @test levelenergy(LevelData(-3.288e15, 2.0, 1, "", 0, 0.0, 0), 1, 1) < 0
    @test levelenergy(LevelData(3.288e15, 2.0, 9, "", -1, 0.0, 0), 9, 1) == 0
    @test levelweight(LevelData(0.0, 0.0, 0, "", 0, 0.0, 0), 3) == 18.0
    @test levelquantum(LevelData(0.0, 2.0, 0, "", 0, 0.0, 0), 3) == (3, false)
    @test levelquantum(LevelData(0.0, 2.0, -2, "", 0, 0.0, 0), 3) == (2, true)

    # the hydrogen and helium files, against the level table that TLUSTY prints (hhe35nl.6)
    table = Dict{Int,NamedTuple}()
    for line in eachline(joinpath(REF, "hhe", "levels.txt"))
        t = split(line)
        table[parse(Int, t[1])] = (label = join(t[2:end-12], ' '), freq = fortranparse(t[end-9]), g = fortranparse(t[end-8]),
                                   nq = parse(Int, t[end-7]), imodl = parse(Int, t[end-3]))
    end
    spec = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    ions = [i for i in spec.ions if i.ilast == 0]
    @test length(table) == 39
    for (ion, lv) in zip(ions, levels(spec))
        data = read(joinpath(REF, "data", basename(ion.file)), AtomicData; nlevels = ion.nlevels)
        @test length(data.levels) == ion.nlevels
        for (j, level) in enumerate(data.levels)
            row = table[lv.nfirst+j-1]
            @test levelenergy(level, j, lv.iz) / constants().PLANCK ≈ row.freq rtol = 1e-7
            @test levelweight(level, j) == row.g
            @test levelquantum(level, j)[1] == row.nq
            @test join(split(level.label), ' ') == row.label
        end
    end
    h = read(joinpath(REF, "data", "h1.dat"), AtomicData; nlevels = 9)
    @test (length(h.continuum), length(h.lines)) == (9, 36)
    @test h.continuum[1].threshold == 2.6e15 && h.continuum[1].upper == 10
    @test h.lines[1].profile == LineProfile(true, 3, 27, 1022.0, 0.0, nothing, nothing)
    @test h.lines[end].mode == 0 && h.lines[end].lower == 8
    he1 = read(joinpath(REF, "data", "he1.dat"), AtomicData)
    @test length(he1.levels) >= 14
    @test length(read(joinpath(REF, "data", "he1.dat"), AtomicData; nlevels = 14).levels) == 14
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

@testset "Optional records of the deck" begin
    star = read(joinpath(REF, "hhe", "hhe35nl.5"), String)
    disk = read(joinpath(REF, "disk", "d1lt.5"), String)
    mktempdir() do tmp
        # a deck with a keyword file `k` and `extra` appended after the ion table
        function deck(base, keywords, extra; ltgrey = nothing)
            write(joinpath(tmp, "k"), keywords)
            t = replace(base, r"''|'param'" => "'k'")
            ltgrey === nothing || (t = replace(t, r"^ *[TF] +[TF]"m => ltgrey))
            read(IOBuffer(t * extra), Spec; dir = tmp)
        end

        # nothing optional: no records are consumed, and trailing text after the ion table is ignored
        s = deck(star, "", "garbage that is not read\n")
        @test isempty(s.changes) && s.blanketing === nothing && s.grid === nothing

        # ICHANG < 0: one record for each of the 39 levels
        records = join(("$i 0 0 0 0 0 0.\n" for i in 1:39), "")
        s = deck(star, "ICHANG=-1", records)
        @test length(s.changes) == 39 && s.changes[5] == LevelChange(5, 0, 0, 0, 0, 0, 0.0)
        @test nlevel(s) == 39
        s = deck(star, "ICHANG=-1", "0 1 11 0 0 0 2.5\n" * records[1:end-1])    # with a Saha-Boltzmann record first
        @test s.changes[1] == LevelChange(0, 1, 11, 0, 0, 0, 2.5)
        @test_throws EOFError deck(star, "ICHANG=-1", "1 0 0 0 0 0 0.\n")       # too few records
        @test isempty(deck(star, "ICHANG=1", records).changes)                  # ICHANG > 0 needs no records
        @test isempty(deck(star, "ICHANG=-1", ""; ltgrey = " F  T").changes)    # an LTE-grey model starts from scratch

        # wind blanketing
        s = deck(star, "IWINBL=3", "0.1 0.2 0.3\n 2\n 1 5 0.9\n 7 8 0.8\n")
        @test s.blanketing == WindBlanketing(3, Float64[], (0.1, 0.2, 0.3), [(1, 5, 0.9), (7, 8, 0.8)])
        @test_throws ArgumentError deck(star, "IWINBL=1", "0.5 0.5 0.5\n")      # the number of frequencies is needed
        s = read(IOBuffer(replace(star, "''" => "'k'") * "0.5 0.6\n0.7\n"), Spec; dir = (write(joinpath(tmp, "k"), "IWINBL=2"); tmp), nfreq = 3)
        @test s.blanketing == WindBlanketing(2, [0.5, 0.6, 0.7], (0.0, 0.0, 0.0), Tuple{Int,Int,Float64}[])
        @test deck(star, "IWINBL=3 TRAD=20000.", "0.1 0.2 0.3\n 0\n").blanketing === nothing   # irradiation turns it off

        # depth grid of the LTE-grey model
        @test deck(star, "IDGREY=1", "0.001 1000. 100.\n"; ltgrey = " T  T").grid == DepthGrid(1, [0.001, 1000.0, 100.0])
        s = deck(star, "ND=4 IDGREY=2", "1e-3 1e-1 1. 10.\n"; ltgrey = " T  T")
        @test s.grid == DepthGrid(2, [1e-3, 1e-1, 1.0, 10.0])
        @test deck(star, "IDGREY=3", ""; ltgrey = " T  T").grid === nothing
        @test deck(star, "IDGREY=1", "0.001 1000. 100.\n").grid === nothing       # only LTGREY reads it
        @test deck(disk, "IDGREY=4", "1e-2\n").grid == DepthGrid(4, [1e-2])
        @test deck(disk, "IDGREY=6", "1e-3 5.\n").grid == DepthGrid(6, [1e-3, 5.0])
        @test deck(disk, "IDGREY=1", "").grid === nothing
        # records are consumed in the order CHANGE, albedos, grid (the last needs LTGREY, the first does not)
        s = deck(disk, "IWINBL=3 IDGREY=2", "0.1 0.2 0.3\n 1\n 1 2 0.5\n 1e-2\n")
        @test s.blanketing.ranges == [(1, 2, 0.5)] && s.grid == DepthGrid(2, [1e-2])
    end

    # an explicit H- ion switches off the additional H- opacity, but not the count of additional opacities
    plain = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
    s = read(joinpath(REF, "optab", "g55nres.5"), Spec)
    @test any(i -> i.atom == 1 && i.charge == -1, s.ions)
    @test s.options.iophmi == 1 && resolve(s).options.iophmi == 0 && resolve(s).iopadd == 13   # the .6 file prints 13 and IOPHMI = 0
    @test resolve(plain).options.iophmi == 1
    @test [(l.label, l.nfirst, l.nnext) for l in levels(s)][1:3] == [(" H 0", 1, 2), (" H 1", 2, 11), ("Mg 1", 12, 53)]
end

@testset "Atoms: levels and transitions of the explicit ions" begin
    # the table of levels that TLUSTY prints: number, label, ion, ionization frequency, g, n, ion index, ..., LTE flag
    function leveltable(path)
        rows = NamedTuple[]
        for line in eachline(path)
            t = split(line)
            push!(rows, (freq = fortranparse(t[end-9]), g = fortranparse(t[end-8]), nq = parse(Int, t[end-7]),
                         iel = parse(Int, t[end-6]), ilt = parse(Int, t[end-2])))
        end
        rows
    end
    function checklevels(a, table)
        @test length(a.levels) == length(table)
        for (l, row) in zip(a.levels, table)
            @test abs(l.energy) / constants().PLANCK ≈ row.freq rtol = 1e-7 atol = 1e-3
            @test l.g == row.g && l.nquant == row.nq && l.ion == row.iel && l.lte == (row.ilt == 1)
        end
    end

    s = read(joinpath(REF, "hhe", "hhe35nl.5"), Spec)
    a = atoms(s; dir = REF)
    checklevels(a, leveltable(joinpath(REF, "hhe", "levels.txt")))
    @test a.ions == levels(s) && length(a.levels) == nlevel(s) == 39

    # all 255 transitions of the model, 174 of them active; the active ones as TLUSTY lists them
    @test length(a.transitions) == 255 && count(t -> t.mode != 0, a.transitions) == 174
    rows = 0
    for line in eachline(joinpath(REF, "hhe", "transitions.txt"))
        f(r) = strip(line[r])           # fixed columns of the Fortran format, after a carriage-control blank
        t = a.transitions[parse(Int, f(2:7))]
        ifr0, ifr1 = parse(Int, f(42:48)), parse(Int, f(49:55))
        @test (t.lower, t.upper, t.mode, t.icol) == (parse(Int, f(8:12)), parse(Int, f(13:17)), parse(Int, f(32:36)), parse(Int, f(37:41)))
        # the oscillator strength of a merged superline is recomputed later (ODFHYS)
        abs(t.mode) == 2 && isline(t) || @test t.osc ≈ fortranparse(f(56:67)) rtol = 2e-3
        fr0 = fortranparse(f(68:79))
        @test t.frequency ≈ fr0 rtol = 2e-3 atol = 1e-3
        isline(t) && t.ifreq0 != 0 && @test t.ifreq1 - t.ifreq0 == ifr1 - ifr0     # number of frequency points of the line
        rows += 1
    end
    @test rows == 174
    @test all(t -> (t.mode != 0) == (t.data isa ContinuumData ? true : t.mode != 0), a.transitions)

    # the data of a few transitions
    lyα = a.transitions[10]
    @test isline(lyα) && (lyα.lower, lyα.upper, lyα.mode, lyα.iprof) == (1, 2, -1, 2)
    @test lyα.profile == LineProfile(true, 3, 53, -1022.0, 0.75 * 35000.0, nothing, nothing)   # full profile: 2*27-1 points
    @test a.transitions[1].threshold == 2.6e15 && !isline(a.transitions[1])
    @test a.levels[9].ifwop == -1 && a.levels[9].energy == 0              # merged level
    @test a.levels[10].g == 1 && a.levels[10].energy == 0 && a.levels[10].label == " H 2"

    # the lines are switched off by ILVLIN (the continuum step), the continua stay
    nc = atoms(read(joinpath(REF, "hhe", "hhe35nc.5"), Spec); dir = REF)
    @test count(t -> t.mode != 0, nc.transitions) == 37 && all(t -> !isline(t) || t.mode == 0, nc.transitions)

    # frequency window and cutoffs
    mktempdir() do tmp
        deck(kw) = (write(joinpath(tmp, "k"), kw);
                    read(IOBuffer(replace(read(joinpath(REF, "hhe", "hhe35nl.5"), String), "''" => "'k'")), Spec; dir = tmp))
        w = atoms(deck("FRLMAX=1.5e15 FRLMIN=1e14"); dir = REF)
        @test all(t -> t.mode == 0 || 1e14 < t.frequency < 1.5e15, filter(isline, w.transitions))
        @test count(t -> isline(t) && t.mode != 0, w.transitions) < count(t -> isline(t) && t.mode != 0, a.transitions)
        c = atoms(deck("CUTLYM=912. CUTBAL=3646."); dir = REF)
        @test c.transitions[1].threshold ≈ 2.997925e18 / 912 && c.transitions[2].threshold ≈ 2.997925e18 / 3646
        @test c.transitions[3].threshold == a.transitions[3].threshold
        # hydrogen line profile modes
        @test atoms(deck("IHYDPR=1"); dir = REF).ihydpr == 21
        @test count(t -> t.iprof == 3, atoms(deck("IHYDPR=1"); dir = REF).transitions) > 0
        @test atoms(deck("IHYDPR=2"); dir = REF).ihydpr == 22
        # with an opacity table every classical line of the other elements that has no profile type becomes Voigt
        he = atoms(deck("IOPTAB=1"); dir = REF)
        hel = [t for t in he.transitions if isline(t) && t.ion != 1 && abs(t.mode) == 1 && t.mode != 0]
        plain = [t for t in hel if t.data.ifancy == 0]
        @test !isempty(plain) && all(t -> t.iprof == 1 && t.profile.damping !== nothing && t.profile.intmod == 3, plain)
        @test all(t -> t.iprof == t.data.ifancy, [t for t in hel if t.data.ifancy != 0])
        @test all(t -> t.profile.nf >= 9 && t.profile.lcomp, plain)
    end

    # white dwarf: hydrogen only, with the Lemke profiles
    cwd = read(joinpath(REF, "cwd", "t100g80l.5"), Spec)
    w = atoms(cwd; dir = REF)
    checklevels(w, leveltable(joinpath(REF, "cwd", "levels.txt")))
    @test w.ihydpr == 22

    # an ion with a negative number of levels is kept in LTE
    lte = replace(read(joinpath(REF, "hhe", "hhe35nl.5"), String), "2     0    14      0" => "2     0   -14      0")
    sl = read(IOBuffer(lte), Spec)
    @test [i.lte for i in sl.ions if i.ilast == 0] == [false, true, false] && [i.nlevels for i in sl.ions if i.ilast == 0] == [9, 14, 14]
    @test all(l -> l.lte, atoms(sl; dir = REF).levels[11:24])
end

# The same for the opacity-table case, if the full data directory is available
if haskey(ENV, "TLUSTY_DATA") && isdir(expanduser(ENV["TLUSTY_DATA"]))
    @testset "Atoms: all-element model (TLUSTY_DATA)" begin
        dir = dirname(rstrip(expanduser(ENV["TLUSTY_DATA"]), '/'))
        s = read(joinpath(REF, "optab", "g55nres.5"), Spec)
        a = atoms(s; dir)
        @test length(a.levels) == 112
        for (l, line) in zip(a.levels, eachline(joinpath(REF, "optab", "levels.txt")))
            t = split(line)
            @test abs(l.energy) / constants().PLANCK ≈ fortranparse(t[end-9]) rtol = 1e-7 atol = 1e-3
            @test (l.g, l.nquant, l.ion, l.lte) == (fortranparse(t[end-8]), parse(Int, t[end-7]), parse(Int, t[end-6]), t[end-2] == "1")
        end
    end
end

@testset "Equation of state" begin
    S = StellarAtmospheres
    @testset "tables" begin
        # DATA literals without a D exponent are single precision in Fortran
        @test S.ATOMIC_WEIGHT[1] == Float64(1.008f0) && S.ATOMIC_WEIGHT[1] != 1.008
        @test S.ELEMENT_SYMBOL[[1, 2, 26, 99]] == ["H", "He", "Fe", "Es"]
        @test size(S.IONIZATION_ENERGY) == (99, 26)
        @test S.IONIZATION_ENERGY[1, 1] ≈ 13.595 rtol = 1e-6
        @test size(S.PARTITION_INDEX) == (5, 30) && sum(S.PARTITION_NSERIES) == length(S.PARTITION_XL) == 222
        @test sum(S.PARTITION_NTERMS) == length(S.PARTITION_ALPHA) == 678
    end
    @testset "chemistry" begin
        c = chemistry(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec))
        @test (c.mode, c.stage) == ([2, 2, 0, 0, 0, 1, 1, 1], [2, 3, 0, 0, 0, 5, 5, 5])
        @test c.reference == 1 && ndepth(c) == 70
        @test c.abundance[1, 1] == 1.0
        @test S.ABUNDANCE_GS98[2] ≈ 10.93 rtol = 1e-6
        @test c.abundance[2, 1] ≈ 10.0^(S.ABUNDANCE_GS98[2] - 12)
        @test c.ytot[1] ≈ sum(c.abundance[i, 1] for i in 1:8 if c.mode[i] > 0)
        @test c.wmm[1] ≈ c.wmy[1] * constants().HMASS / c.ytot[1]
        @test chemistry(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)).abundance == c.abundance
    end
    @testset "partition functions" begin
        @test partition(1, 2, 30000.0, 1e14, 100.0) == (1.0, 0.0, 0.0)           # bare proton
        @test partition(1, 3, 30000.0, 1e14, 100.0) == (0.0, 0.0, 0.0)           # no such ion
        @test 1 < partition(2, 1, 20000.0, 1e14, 80.0)[1] < partition(2, 1, 30000.0, 1e14, 80.0)[1]   # He I grows with T
        @test partition(7, 6, 4e4, 1e14, 50.0)[1] == 1.0                         # He-like N VI
        @test partition(8, 8, 4e4, 1e14, 50.0)[1] > partition(8, 8, 4e4, 1e20, 50.0)[1] > 2   # H-like O VIII: pressure ionization with ne
        @test partition(30, 7, 3e4, 1e14, 50.0) == (Float64(S.PARTITION_GROUND[30-7+1]), 0.0, 0.0)
        @test partition(6, 8, 3e4, 1e14, 50.0) == (1.0, 0.0, 0.0)                # stage above the atomic number
        @test partition(8, 6, 15000.0, 1e14, 50.0)[1] == 2.0                     # O VI below 18000 K
        @test partition(26, 5, 3e4, 1e14, 50.0)[1] ≈ pffe(5, 3e4, 1e14)[1]          # Fe V from the tables of Fischel and Sparks
        @test_throws ArgumentError partition(1, 1, 12000.0, 1e14, 50.0; irwin = 1)
        @test_throws ArgumentError partition(40, 1, 3e4, 1e14, 50.0)
    end
    @testset "electron density against TLUSTY" begin
        c = chemistry(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec))
        rows = [parse.(Float64, split(replace(l, "D" => "e"))) for l in eachline(joinpath(REF, "hhe", "eldens.txt"))]
        @test length(rows) == 158
        # columns: depth, T, N, ne/N guess, ne, ne/N: every call of ELDENS made while building the LTE-grey model
        for r in rows
            res = electrons(c, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-12
            @test res[2] ≈ r[6] rtol = 1e-12
        end
        @test_throws ArgumentError electrons(c, 1, 8000.0, 1e15)
        # Fe IV to IX (Fischel and Sparks) and Ni IV to IX (Kurucz levels), against TLUSTY 208
        els = (1e8, 1e13, 1e17)
        feni = [split(l) for l in eachline(joinpath(REF, "data", "pffeni.txt")) if !startswith(l, "#")]
        @test length(feni) == 210
        for f in feni
            ion, k, T = parse(Int, f[2]), parse(Int, f[3]), parse(Float64, f[4])
            ref = parse.(Float64, f[5:7])
            res = f[1] == "F" ? pffe(ion, T, els[k]) : pfni(ion, T)
            @test all(isapprox.(collect(res), ref; rtol = 1e-11, atol = 1e-14 * abs(ref[1])))
            @test partition(f[1] == "F" ? 26 : 28, ion, T, els[max(k, 1)], 5.0)[1] == res[1]
        end
        @test pfni(6, 8000.0) == (6.0, 0.0, 0.0) && pfni(9, 11999.0)[1] == 21.0       # ground-state weights below 12000 K
        @test_throws ArgumentError pffe(4, 2500.0, 1e13)
        @test_throws ArgumentError pffe(3, 20000.0, 1e13)

        # with Fe and Ni among the elements: the stages IV to IX use the special partition functions
        cf = chemistry(read(joinpath(REF, "hhe", "hhe35fe.5"), Spec); dir = REF)
        fe = [parse.(Float64, split(l)) for l in eachline(joinpath(REF, "hhe", "eldensfe.txt")) if !startswith(l, "#")]
        @test length(fe) == 158
        for r in fe
            res = electrons(cf, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-12
            @test res[2] ≈ r[6] rtol = 1e-12
        end

        # below 9000 K: H⁻, H₂ and H₂⁺ take part in the balance of hydrogen
        cc = chemistry(read(joinpath(REF, "hhe", "hhe35lt.5"), Spec); dir = REF)
        cool = [parse.(Float64, split(l)) for l in eachline(joinpath(REF, "hhe", "eldenscool.txt")) if !startswith(l, "#")]
        @test length(cool) == 142
        for r in cool
            res = electrons(cc, Int(r[1]), r[2], r[3], r[4])
            @test res[1] ≈ r[5] rtol = 1e-11
            @test res[2] ≈ r[6] rtol = 1e-11
        end
        @test electrons(cc, 1, 5000.0, 1e15)[2] < 1e-3                   # the starting guess depends on T
        @test electrons(cc, 1, 3500.0, 1e15)[1] > 0                      # the branch for T < 4000 K
        @test irwinmol(cc.irwintable, 2, 5000.0)[1] ≈ 50.89236524864765 rtol = 1e-12
        @test irwinmol(cc.irwintable, 2, 20000.0) == (1.0, 0.0)
        @test electrons(c, 1, 3e4, 1e15)[1] ≈ electrons(c, 1, 3e4, 1e15, 0.3)[1] rtol = 2e-3   # the iteration is only converged to 1e-3
    end
end

@testset "Level populations" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = atoms(spec; dir = REF)
    chem = chemistry(spec)
    @testset "occupation probability" begin
        wn, corr = occupation(1e10, 3e4)
        @test length(wn) == StellarAtmospheres.NLMX
        @test all(0 .<= wn .<= 1)
        @test issorted(wn; rev = true)                       # higher levels are dissolved first
        @test occupation(1e14, 3e4)[1][10] < wn[10]          # more dissolved at higher density
        @test occupation(1.0, corr, 1e10, 1.0) ≈ occupation(1e10, 3e4)[1][1] rtol = 1e-12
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
            wop, wn = weights(a, ne, T)
            sbf, usum, g = sabolf(a, ne, T, wn)
            pop = populations(a, chem, id, ne, T, heavy)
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
        pop = populations(a, chem, 5, ne, T, heavy)
        wop, wn = weights(a, ne, T)
        sbf, usum, _ = sabolf(a, ne, T, wn)
        for atom in (1, 2)
            ions = filter(i -> a.ions[i].atom == atom, eachindex(a.ions))
            top = a.ions[last(ions)].nnext
            lowest = a.ions[first(ions)].nfirst
            upper = sum(ne * usum[k] * pop[a.ions[k].nnext] for k in ions)
            @test sum(pop[lowest:top]) + upper ≈ heavy / chem.ytot[5] * chem.abundance[atom, 5] rtol = 1e-10
        end
    end
end

@testset "Continuum opacity" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = atoms(spec; dir = REF)
    chem = chemistry(spec)
    @testset "cross-sections" begin
        @test gaunt(1, 3.3e15) ≈ 0.8 rtol = 0.2
        @test gaunt(11, 1e15) == 1.0
        @test hephot(1, 0, 1, 6e15) ≈ 7.2e-18 rtol = 0.01          # He I ground state near its threshold
        @test hephot(1, 0, 1, 1e15) == 0.0                         # below the edge
        @test hephot(1, 3, 4, 1e15) > 0                            # hydrogenic for l > 2
        k = findfirst(t -> !isline(t) && t.data.ifancy == 1 && t.lower == 1, a.transitions)
        @test photoionization(a, k, 3.0e15) == 0.0                 # no extrapolation below the edge
        @test photoionization(a, k, 4.0e15) ≈ 2.815e29 / 4.0e15^3 * gaunt(1, 4.0e15) rtol = 1e-12
        @test_throws ArgumentError photoionization(a, findfirst(isline, a.transitions), 1e15)
        # the fits and their limits
        @test peach(0.5, 2.0, 3.0, 0.4) ≈ 3.0 * 0.25 * (0.4 + 0.5 * 0.6) * 1e-18 rtol = 1e-14
        @test henry(1.0, 2.0, 3.0, 0.7, 0.2) ≈ 3.0 * (0.2 + 0.7 - 0.4 + 1.0 + 0.2 - 0.7) * 1e-18 rtol = 1e-14
        @test verner(1, 1, 3.3e15) ≈ 6.3e-18 rtol = 0.01          # hydrogen ground state
        @test verner(2, 2, 1.4e16) ≈ 1.6e-18 rtol = 0.2           # He II ground state, 4 times the threshold
        @test_throws ArgumentError verner(15, 1, 1e16)
        @test werner(1, 3.3e15) ≈ 0.8 rtol = 0.2
        @test werner(4, 1e15) == 1.0
        @test koester(1, 3, 2, 3e15, 4.0) == hephot(1, 3, 2, 3e15)   # hydrogenic for l > 2
        @test_throws ArgumentError koester(1, 0, 4, 3e15, 1.0)
        @test heliumcross(8.0, 2, 12, 3e15) == 0.0                   # a switch that SBFHE1 does not know gives zero
        gf = gfree(3e4)
        @test gfree(gf, 0.5) ≈ gfree(gf, 0.5001) rtol = 1e-3
        @test gfree(gf, 10.0) == gf[7]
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
            wop, wn = weights(a, ne, T)
            sbf, _, g = sabolf(a, ne, T, wn)
            pop = populations(a, chem, id, ne, T, rho / chem.wmm[id])
            c = continuum(a, ν, T, ne, pop, wop, wn, g, sbf; irsct = 1, irsche = 1, iophem = 1)
            @test c.abso ≈ ref['A'] rtol = 1e-9
            @test c.emis ≈ ref['E'] rtol = 1e-9
            @test c.scat ≈ ref['C'] rtol = 1e-9
            ross, planck = means(ν, w, c, T)
            @test ross ≈ opros rtol = 1e-9
            @test planck ≈ oppla rtol = 1e-9
        end
    end
    @testset "cross-sections against TLUSTY" begin
        # SIGK of TLUSTY for the transitions of this model, as it is, and with the switch and parameters replaced
        fit(s0, alf, bet, gam) = FitCrossSection(s0, alf, bet, gam)
        variants = Dict(
            2 => (2, fit(1.5, 6.0, 0.4, 0.0)), 3 => (2, fit(1.5, 6.0, 0.4, 1500.0)), 4 => (2, fit(1.5, 6.0, 0.4, 1.2e15)),
            5 => (3, fit(2.0, 6.0, 1.1, 0.3)), 6 => (4, fit(-39.5, 2.4, -0.3, 0.0)), 7 => (5, nothing),
            8 => (6, SixParameterCrossSection((-1.0, -2.5, 0.4, -0.05, 0.003, -0.0002))), 9 => (7, nothing))
        function replaced(itr, v)
            tr = a.transitions[itr]
            d = tr.data
            ifancy, cross = v == 10 ? (d.ifancy + 10, d.cross) : variants[v]
            nd = ContinuumData(d.lower, d.upper, d.mode, ifancy, d.icolis, d.ifrq0, d.ifrq1, d.osc, d.cpar,
                               d.frequency, d.threshold, cross, d.collisions)
            trs = copy(a.transitions)
            trs[itr] = StellarAtmospheres.Transition(tr.ion, tr.lower, tr.upper, tr.mode, tr.osc, tr.cpar, tr.icol, tr.frequency,
                                                     tr.threshold, tr.ifreq0, tr.ifreq1, tr.iprof, tr.profile, nd)
            StellarAtmospheres.Atoms(a.ions, a.levels, trs, a.ihydpr, a.irwin, a.irwintable)
        end
        lines = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "crosssection.txt")))
        @test length(lines) > 400
        bad = 0
        for l in lines
            itr, v, mode = parse.(Int, split(l)[1:3])
            ν, σ = parse.(Float64, split(l)[4:5])
            σj = photoionization(v == 1 ? a : replaced(itr, v), itr, ν, mode)
            bad += !isapprox(σj, σ; rtol = 1e-12, atol = 0)
        end
        @test bad == 0
        @test Set(parse(Int, split(l)[2]) for l in lines) == Set(1:10)
    end
    @testset "H⁻" begin
        c = 2.99792458e17
        @test ylintp(2.5, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == 6.5 == ylintp(2.5, [3.0, 2.0, 1.0], [9.0, 4.0, 1.0])
        @test ylintp(4.0, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == 14.0 && ylintp(0.0, [1.0, 2.0, 3.0], [1.0, 4.0, 9.0]) == -2.0   # extrapolation
        @test sbfhmi(c / 900.0) ≈ 39.77e-18 rtol = 1e-6          # a point of the table
        @test sbfhmi(c / 1700.0) == 0.0 == sbfhmi(1e14)         # beyond the threshold at 1643.91 nm
        @test 1e-17 < sbfhmi(c / 850.0) < 5e-17                  # the maximum near 850 nm
        @test sffhmi(1e17, c / 5000.0, 5040.0) > sffhmi(1e17, c / 1000.0, 8000.0) > 0
        @test hminus(c / 500.0, 10000.0, 1e14, 1e17) > 0
        wop, wn = weights(a, 1e12, 15000.0)
        sbf, _, g = sabolf(a, 1e12, 15000.0, wn)
        pop = populations(a, chem, 1, 1e12, 15000.0, 1e13)
        ν = [3e14, 1e15, 3e15]
        base = continuum(a, ν, 15000.0, 1e12, pop, wop, wn, g, sbf)
        withhm = continuum(a, ν, 15000.0, 1e12, pop, wop, wn, g, sbf; iophmi = 1)
        ah = pop[a.ions[findfirst(i -> i.atom == 1 && i.iz == 1, a.ions)].nfirst]
        @test withhm.abso - base.abso ≈ [hminus(f, 15000.0, 1e12, ah) * (1 - exp(-constants().HK * f / 15000.0)) for f in ν] rtol = 1e-9
        @test withhm.scat == base.scat
        # the H⁻ opacity is ignored above 20000 K
        @test continuum(a, ν, 25000.0, 1e12, pop, wop, wn, g, sbf; iophmi = 1).abso == continuum(a, ν, 25000.0, 1e12, pop, wop, wn, g, sbf).abso
    end
end

@testset "Frequency grid" begin
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = atoms(spec; dir = REF)
    f = frequencies(spec, a)
    ops = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "opacity.txt")))
    ν = parse.(Float64, split(ops[1])[2:end])
    w = parse.(Float64, split(ops[2])[2:end])
    ref = filter(l -> !startswith(l, "#"), readlines(joinpath(REF, "hhe", "frequencies.txt")))
    g = [split(l) for l in ref if startswith(l, "G")]
    @testset "against TLUSTY" begin
        @test length(f) == 128
        @test f.ν == ν
        @test f.w ≈ w rtol = 1e-13
        @test f.ijx == [parse(Int, x[3]) for x in g]
        @test f.wch ≈ [parse(Float64, replace(x[4], "D" => "e")) for x in g] rtol = 1e-13
        @test f.ijfl == parse.(Int, split(only(filter(l -> startswith(l, "L"), ref))[2:end]))
        for l in ref
            startswith(l, "R") || continue
            k, i0, i1 = parse.(Int, split(l[2:end]))
            @test (f.ifr0[k], f.ifr1[k]) == (i0, i1)
        end
    end
    @testset "properties" begin
        @test issorted(f.ν; rev = true)
        @test f.ν[1] == 8e11 * 35000
        @test sum(f.w) ≈ f.ν[1] - f.ν[end] rtol = 1e-6          # the weights integrate a constant
        @test all(isline(t) ? f.ifr1[k] == 0 : f.ifr1[k] > 0 for (k, t) in enumerate(a.transitions))
        @test frequencies(a, 35000.0; nfread = 50).ν == f.ν
        @test_throws ArgumentError frequencies(a, 35000.0; nfread = 0)
        # the logarithmic variants follow the Fortran source, which uses the first interval for every weight; they
        # were not compared with a TLUSTY run, so only the layout is checked
        for kw in ((ntail = -1,), (ntail = -41, Δνtail = 0.25), (icompt = 1,))
            h = frequencies(a, 35000.0; nfread = 50, kw...)
            @test issorted(h.ν; rev = true)
            @test h.ν[1] == 8e11 * 35000 && length(h) > 40
        end
    end
end

@testset "LTE-grey model" begin
    @testset "functions" begin
        @test expint(0.5) ≈ 0.5597736 rtol = 1e-6
        @test expint(2.0) ≈ 0.04890051 rtol = 1e-6
        @test hopf(1000.0) == 0.71044609
        q = hopf.([0.01, 0.1, 1.0, 10.0])
        @test issorted(q) && 0.57 < q[1] && q[end] < 0.7105
        x = collect(0.0:0.5:4.0)
        @test interpolate(x, x .^ 2, [0.25, 1.3, 3.9], 3) ≈ [0.0625, 1.69, 15.21]
        @test interpolate(x, 10.0 .^ x, [1.25, 2.2], 3; logy = true) ≈ [10.0^1.25, 10.0^2.2] rtol = 1e-5
    end
    spec = read(joinpath(REF, "hhe", "hhe35lt.5"), Spec)
    a = atoms(spec; dir = REF)
    chem = chemistry(spec)
    f = frequencies(spec, a)
    m = ltegrey(spec, a, chem, f)
    @testset "against TLUSTY" begin
        ref = [parse.(Float64, split(l)[2:end]) for l in readlines(joinpath(REF, "hhe", "ltegrey.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test ndepth(m) == length(ref) == 70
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
        m2 = constants(() -> ltegrey(spec, a, chem, f), Constants())
        @test m2.dm ≈ m.dm rtol = 2e-3
        @test m2.temp ≈ m.temp rtol = 2e-3
        @test m2.elec ≈ m.elec rtol = 2e-2
        @test constants() == tlusty()                        # the global set was not changed
    end
    @testset "convection" begin
        # thermodynamics and mixing length, against values from the equations
        @test cubic(0.0 + 1e-3, 2.0, 0.5) * (2.0 + cubic(1e-3, 2.0, 0.5) + 1e-3 * cubic(1e-3, 2.0, 0.5)^2) ≈ 0.5 rtol = 1e-9
        @test cubic(5.0, 0.3, 0.02) * (0.3 + cubic(5.0, 0.3, 0.02) + 5.0 * cubic(5.0, 0.3, 0.02)^2) ≈ 0.02 rtol = 1e-9
        cc = chemistry(read(joinpath(REF, "hhe", "hhe115conv.5"), Spec); dir = REF)
        g = gradients(cc, 52, 12000.0, 5e3, 1e-3)
        @test 0.0 < g.grdadb < 0.4 && g.heatcp > 0 && g.dlrdlt < 0 && g.rho > 0
        @test gradients(cc, 52, 12000.0, 5e3, 1e-3; ifentr = 0).grdadb ≈ g.grdadb rtol = 5e-2      # the energy and entropy routes agree
        mixl(delta; hmix = 1.0) = mixinglength(cc, 52, 12000.0, 5e3, 5e3, 1e-3, 100.0, delta; hmix, grav = 1e4, flux = 1e10, aconml = 1 / 8, bconml = 1 / 2, cconml = 16.0)
        @test mixl(0.1).flxcnv == 0 == mixl(0.1; hmix = -1.0).flxcnv                                   # stable layers carry no convective flux
        @test mixl(0.9).flxcnv > 0 && mixl(0.9).vconv > 0
        @test mixl(0.9; hmix = 2.0).flxcnv > mixl(0.9; hmix = 1.0).flxcnv                              # a longer mixing length carries more
        @test_throws ArgumentError entene(chemistry(read(joinpath(REF, "hhe", "hhe115conv.5"), Spec)), 12000.0, 1e15, 1e14, 1e14, 1e14, fill(0.5, 30, 2))

        # a model with a weakly convective layer
        cs = read(joinpath(REF, "hhe", "hhe115conv.5"), Spec)
        ca = atoms(cs; dir = REF)
        cm = ltegrey(cs, ca, chemistry(cs; dir = REF), frequencies(cs, ca))
        ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", "ltegreyconv.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test ndepth(cm) == length(ref) == 70
        # TLUSTY itself changes at this level when it is compiled differently: the cubic of the gradient is ill conditioned
        @test cm.dm ≈ col(2) rtol = 2e-4
        @test cm.temp ≈ col(3) rtol = 1e-4
        @test cm.elec ≈ col(4) rtol = 2e-4
        @test cm.dens ≈ col(5) rtol = 2e-4
        # the convective correction to the radiative-equilibrium temperature (column 8) is small and heats layers 46 to 70 only
        shift = cm.temp ./ col(8) .- 1
        @test maximum(shift) > 5e-5 && all(>(-1e-9), shift) && all(abs.(shift[1:44]) .< 1e-9)
        @test all(>(0), cm.popul) && issorted(cm.temp)
    end
    with_options(s, o) = Spec{Float64,typeof(s.object)}(s.object, s.lte, s.ltgrey, s.keywordfile, o, s.nfread,
                          s.iabset, s.pfmode, s.abundances, s.ions, s.changes, s.blanketing, s.grid)
    @testset "H⁻ opacity below 20000 K" begin
        # TLUSTY 208 with the default IOPHMI = 1: the surface layers are at 9300 K
        hs = read(joinpath(REF, "hhe", "hhe115hm.5"), Spec)
        ha = atoms(hs; dir = REF)
        hm = ltegrey(hs, ha, chemistry(hs; dir = REF), frequencies(hs, ha))
        ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", "ltegreyhm.txt")) if !startswith(l, "#")]
        col(k) = [r[k] for r in ref]
        @test ndepth(hm) == length(ref) == 70
        @test hm.dm ≈ col(2) rtol = 1e-9
        @test hm.temp ≈ col(3) rtol = 1e-12
        @test hm.elec ≈ col(4) rtol = 1e-9
        @test hm.dens ≈ col(5) rtol = 1e-9
        nohm = ltegrey(with_options(hs, with(hs.options; iophmi = 0)), ha, chemistry(hs; dir = REF), frequencies(hs, ha))
        @test maximum(abs.(nohm.dm ./ hm.dm .- 1)) > 1e-3                 # the H⁻ opacity matters, a little at 9300 K to 20000 K
    end
    @testset "cool atmosphere" begin
        # TEFF = 7000 K: the surface is at 5700 K, with H⁻, H₂⁺ and the hydrogen molecule; both models against TLUSTY 208
        @test h2plus(1e15, 5700.0, 1e17, 1e12) > 0 && h2plus(1e15, 10000.0, 1e17, 1e12) == 0 && h2plus(4e15, 5700.0, 1e17, 1e12) == 0
        for (deck, reference) in (("hhe7lt", "ltegrey7"), ("hhe7conv", "ltegrey7conv"))
            cs = read(joinpath(REF, "hhe", deck * ".5"), Spec)
            ca = atoms(cs; dir = REF)
            cm = ltegrey(cs, ca, chemistry(cs; dir = REF), frequencies(cs, ca))
            ref = [parse.(Float64, split(l)) for l in readlines(joinpath(REF, "hhe", reference * ".txt")) if !startswith(l, "#")]
            col(k) = [r[k] for r in ref]
            @test ndepth(cm) == length(ref) == 70
            @test cm.dm ≈ col(2) rtol = 1e-9
            @test cm.temp ≈ col(3) rtol = 1e-9
            @test cm.elec ≈ col(4) rtol = 1e-9
            @test cm.dens ≈ col(5) rtol = 1e-9
            @test minimum(cm.temp) < 6000
        end
    end
    @testset "unsupported cases" begin
        with_options(o) = with_options(spec, o)
        @test_throws ArgumentError ltegrey(with_options(with(spec.options; hmix0 = 1.0, ipturb = 1, vtb = 5.0)), a, chem, f)
        @test_throws ArgumentError ltegrey(with_options(with(spec.options; idgrey = 3)), a, chem, f)
        @test_throws ArgumentError ltegrey(with_options(with(spec.options; idgrey = 1)), a, chem, f)   # needs the depth record
    end
end
