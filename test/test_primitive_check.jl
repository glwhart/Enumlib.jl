# Primitive-cell check (30 Nov 2026). The enumeration assumes the parent's basis
# generates every translation of the labeled multilattice (Hart and Forcade 2009,
# Appendix). A supercell entered as the parent would count structures of the
# smaller cell again, so enumerate_structures / count_inequivalent / estimate_cost
# reject it.
using Test
using Enumlib

@testset "primitive-cell check" begin
    # fcc entered as a 4-site simple cubic cell: not primitive.
    A_sc = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    ds_sc = [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]
    p_sc = ParentLattice(A_sc, ds_sc)
    s_sc = Sites([Site(d, [0, 1]) for d in ds_sc])
    @test_throws ArgumentError enumerate_structures(p_sc, s_sc; supercells = VolumeRange(1:1))
    @test_throws ArgumentError count_inequivalent(p_sc, s_sc; supercells = VolumeRange(1:2))
    @test_throws ArgumentError estimate_cost(p_sc, s_sc; supercells = VolumeRange(1:2))

    # The primitive fcc cell is accepted. Of the structures it lists at 4 and 8
    # sites, 2 and 37 have cells whose vectors are all lattice vectors of the cube.
    # Those are the structures the cube should have listed at 4 and 8 sites; with
    # no check it listed 5 and 49, the extras having smaller cells.
    A_fcc = [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0]
    p_fcc = ParentLattice(A_fcc)
    s_fcc = Sites([Site([0.0, 0.0, 0.0], [0, 1])])
    in_cube(sc) = (M = A_fcc * sc.hnf.matrix; all(abs.(M .- round.(M)) .< 1e-9))
    for (n, expected) in ((4, 2), (8, 37))
        e = enumerate_structures(p_fcc, s_fcc; supercells = VolumeRange(n:n))
        @test count(s -> in_cube(e.supercells[s.supercell_id]), e.structures) == expected
    end

    # Rocksalt-like geometry: fcc with sites at 0 and (1/2, 1/2, 1/2). With the
    # same allowed labels on both sites the translation (1/2, 1/2, 1/2) is a
    # symmetry of the labeled multilattice (the cell is simple cubic with half
    # the edge), so it is rejected.
    ds_rs = [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    p_rs = ParentLattice(A_fcc, ds_rs)
    s_uniform = Sites([Site(ds_rs[1], [0, 1]), Site(ds_rs[2], [0, 1])])
    @test_throws ArgumentError count_inequivalent(p_rs, s_uniform; supercells = VolumeRange(1:2))
    # With different allowed labels on the two sites the translation swaps
    # sublattices, is not a symmetry, and the cell is primitive for this problem.
    s_rocksalt = Sites([Site(ds_rs[1], [0, 1]), Site(ds_rs[2], [2])])
    @test Enumlib._check_primitive(Enumlib._effective_parent(p_rs, s_rocksalt)) === nothing

    # Every Bravais or proper multilattice parent passes (hcp, diamond).
    A_hcp = [1.0 -0.5 0.0; 0.0 sqrt(3)/2 0.0; 0.0 0.0 sqrt(8/3)]
    p_hcp = ParentLattice(A_hcp, [[0.0, 0.0, 0.0], [1/3, 2/3, 1/2]])
    @test Enumlib._check_primitive(p_hcp) === nothing
    p_dia = ParentLattice(A_fcc, [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
    @test Enumlib._check_primitive(p_dia) === nothing
end
