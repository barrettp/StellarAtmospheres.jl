using StellarAtmospheres
using StellarAtmospheres: Deck, listvalues, takerecord!, fortranE, fortranparse
using Test

const REF = joinpath(@__DIR__, "reference")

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
        @test sprint(show, o2) == "Options(ifmol = 1, ifryb = 1, ihydpr = 2, chmax = 1.0e-5, taudiv = 0.01, iacc = 40, itek = 40)"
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
