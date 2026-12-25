# The model atoms of the ions in the test cases of the TLUSTY distribution (tests/tlusty and tests/synspec), by
# (atomic number, charge): the data file, the number of its levels that the test cases take and, for Fe II to Fe V,
# the files of the iron lines and of the cross-sections. Most take all the levels of the file; O V, Mg I, Al I, Si I,
# S I, Ca I and Ca II take fewer. He II takes 14 of 20, as the O star cases do (the B star takes all): from level 16
# on, the collisional ionization rate of gas above 1e5 K is the logarithm of a negative number, in TLUSTY too.

"The data file, number of levels and iron files of the standard model atom of an ion."
struct ModelAtom
    file::String
    levels::Int
    iron::Union{Nothing,NTuple{2,String}}
    crosssections::Union{Nothing,String}

    ModelAtom(file, levels) = new("data/" * file, levels, nothing, nothing)
    ModelAtom(file, levels, lines, crosssections) =
        new("data/" * file, levels, ("data/" * lines * ".gam", "data/" * lines * ".lin"), "data/" * crosssections)
end

const IONS = Dict{Tuple{Int,Int},ModelAtom}(
    (1, -1) => ModelAtom("hmin.dat", 1),
    (1, 0) => ModelAtom("h1.dat", 9),
    (2, 0) => ModelAtom("he1.dat", 24),
    (2, 1) => ModelAtom("he2.dat", 14),
    (6, 0) => ModelAtom("c1.dat", 40),
    (6, 1) => ModelAtom("c2.dat", 22),
    (6, 2) => ModelAtom("c3_34+12lev.dat", 46),
    (6, 3) => ModelAtom("c4.dat", 25),
    (7, 0) => ModelAtom("n1.dat", 34),
    (7, 1) => ModelAtom("n2_32+10lev.dat", 42),
    (7, 2) => ModelAtom("n3.dat", 32),
    (7, 3) => ModelAtom("n4_34+14lev.dat", 48),
    (7, 4) => ModelAtom("n5.dat", 16),
    (8, 0) => ModelAtom("o1_23+10lev.dat", 33),
    (8, 1) => ModelAtom("o2_36+12lev.dat", 48),
    (8, 2) => ModelAtom("o3_28+13lev.dat", 41),
    (8, 3) => ModelAtom("o4.dat", 39),
    (8, 4) => ModelAtom("o5.dat", 6),
    (10, 0) => ModelAtom("ne1_23+12lev.dat", 35),
    (10, 1) => ModelAtom("ne2_23+9lev.dat", 32),
    (10, 2) => ModelAtom("ne3_22+12lev.dat", 34),
    (10, 3) => ModelAtom("ne4.dat", 12),
    (12, 0) => ModelAtom("mg1.t", 41),
    (12, 1) => ModelAtom("mg2.dat", 25),
    (13, 0) => ModelAtom("al1.t", 10),
    (13, 1) => ModelAtom("al2_20+9lev.dat", 29),
    (13, 2) => ModelAtom("al3_19+4lev.dat", 23),
    (14, 0) => ModelAtom("si1.t", 45),
    (14, 1) => ModelAtom("si2_36+4lev.dat", 40),
    (14, 2) => ModelAtom("si3.dat", 30),
    (14, 3) => ModelAtom("si4.dat", 23),
    (16, 0) => ModelAtom("s1.t", 41),
    (16, 1) => ModelAtom("s2_23+10lev.dat", 33),
    (16, 2) => ModelAtom("s3_29+12lev.dat", 41),
    (16, 3) => ModelAtom("s4_33+5lev.dat", 38),
    (16, 4) => ModelAtom("s5_20+5lev.dat", 25),
    (20, 0) => ModelAtom("ca1.t", 15),
    (20, 1) => ModelAtom("ca2.t", 18),
    (26, 0) => ModelAtom("fe1.dat", 30),
    (26, 1) => ModelAtom("fe2va.dat", 36, "gf2601", "fe2p_14+11lev.rap"),
    (26, 2) => ModelAtom("fe3va.dat", 50, "gf2602", "fe3p_22+7lev.rap"),
    (26, 3) => ModelAtom("fe4va.dat", 43, "gf2603", "fe4p_21+11lev.rap"),
    (26, 4) => ModelAtom("fe5va.dat", 42, "gf2604", "fe5p_19+11lev.rap"),
)
