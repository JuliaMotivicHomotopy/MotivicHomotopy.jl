# V2.0 features: étale diagonalization, multiplication matrix / trace / norm
# TEST blocks, transferGW, unstable degrees.
#
# Provenance: M2 TESTs 34, 36-39 of A1BrouwerDegrees v2.1, on the development
# branch of Macaulay2 (inline asserts) + M2 1.25.11 capture runs for literal
# references. Univariate unstable-degree Gram matrices compare LITERALLY
# (fixed monomial order, no basis call), unlike the multivariate stable degrees.
# The transfer tests take their inputs from M2 TESTs 40-41, but derive the
# expected values independently ("consistency"): trace forms by Newton's
# identities, the determinant identity det = det(T)^n N(det M), the signature at
# the real embeddings, the defining entries Tr(M[i, j] b_s b_t), and Hecke's
# restriction of scalars. The transfer over a finite field is checked against
# Oscar's absolute trace, the étale algebra presenting the field, and the
# discriminant rule of [KW17, Lemma 58, p. 29].
#
# [KW17] J. L. Kass and K. Wickelgren, *An arithmetic count of the lines on a
# smooth cubic surface*, Compositio Math. 157 (2021), 677-709,
# arXiv:1708.01175. Lemma and page numbers refer to arXiv version 1.
#
# Porting notes:
# - multiplication_matrix uses M2's basis order (ascending standard monomials), so
#   Tests 38/39 compare literally.
# - Test 38: M2's F = frac(GF(2)[x]/(x^2+x+1)) is the field GF(4); ported with
#   GF(2,2), whose generator satisfies the same minimal polynomial x^2+x+1.
# - Test 39: ported over the number field QQ[x]/(x^5-x-1); the expected values
#   depend only on the relation y^3 = -3y-2, not on x's minimal polynomial.

using Test
using Oscar
using MotivicHomotopy

@testset "M2 Test 34 — diagonalization over étale algebras" begin
    Rp, (x,) = polynomial_ring(QQ, ["x"])
    A, _ = quo(Rp, ideal(Rp, [x^2 + 1]))     # étale domain -> field path
    Sp, (y,) = polynomial_ring(QQ, ["y"])
    S, _ = quo(Sp, ideal(Sp, [y^2 - 1]))     # étale non-domain -> ring path
    G1 = GWClass(matrix(A, 2, 2, [A(1), A(2), A(2), A(x)]))
    G2 = GWClass(matrix(S, 2, 2, [S(1), S(2), S(2), S(y)]))
    G3 = GWuClass(matrix(A, 2, 2, [A(1), A(2), A(2), A(x)]))
    G4 = GWuClass(matrix(S, 2, 2, [S(1), S(2), S(2), S(y)]))
    DA = matrix(A, 2, 2, [A(1), A(0), A(0), A(x - 4)])
    DS = matrix(S, 2, 2, [S(1), S(0), S(0), S(y - 4)])
    @test diagonal_class(G1) == GWClass(DA)               # M2: === makeGWClass {{1,0},{0,x-4}}
    @test diagonal_class(G2) == GWClass(DS)
    @test diagonal_class(G3) == GWuClass(DA, gw_scalar(G3))
    @test diagonal_class(G4) == GWuClass(DS, gw_scalar(G4))
    @test stable_part(G3) == G1
    @test stable_part(G4) == G2
    # pivot != 1 distinguishes the two algorithms (M2 capture):
    # ring path (non-domain) is fraction-free; field path (domain) divides
    @test diagonalize_via_congruence(matrix(S, 2, 2, [S(2), S(1), S(1), S(y)])) ==
        matrix(S, 2, 2, [S(2), S(0), S(0), S(4 * y - 2)])
    @test diagonalize_via_congruence(matrix(A, 2, 2, [A(2), A(1), A(1), A(x)])) ==
        matrix(A, 2, 2, [A(2), A(0), A(0), A(x) - A(1) * inv(A(2))])
end

@testset "Diagonalization over QQ x QQ with a zero-divisor pivot (consistency)" begin
    # In S = QQ[y]/(y^2 - 1) = QQ x QQ the pivot y + 1 vanishes at y = -1; the
    # result must still be congruent to the input on both factors y = 1, y = -1
    Sp, (y,) = polynomial_ring(QQ, ["y"])
    S, _ = quo(Sp, ideal(Sp, [y^2 - 1]))
    at(M, s) = map_entries(e -> evaluate(lift(e), [QQ(s)]), M)
    for M in (matrix(S, 2, 2, [S(y + 1), S(1), S(1), S(0)]),
              matrix(S, 3, 3, [S(y + 1), S(1), S(2), S(1), S(0), S(y), S(2), S(y), S(3)]))
        D = diagonalize_via_congruence(M)
        @test all(iszero(D[i, j]) for i in 1:nrows(D), j in 1:ncols(D) if i != j)
        for s in (1, -1)
            @test !iszero(det(at(D, s)))
            @test is_isomorphic_form(GWClass(at(D, s)), GWClass(at(M, s)))
        end
        # the diagonal class has the same transfer as the class itself
        @test is_isomorphic_form(transfer_gw(diagonal_class(GWClass(M))),
                                 transfer_gw(GWClass(M)))
    end
end

@testset "Diagonalization over QQ x QQ with the pivot from a later basis vector (consistency)" begin
    # At y = -1 the form is [0 1; 1 -2]: e_1 and e_1 + e_2 are isotropic there,
    # so the pivot must come from e_2. At y = 1 it is diag(2, 1).
    Sp, (y,) = polynomial_ring(QQ, ["y"])
    S, _ = quo(Sp, ideal(Sp, [y^2 - 1]))
    at(M, s) = map_entries(e -> evaluate(lift(e), [QQ(s)]), M)
    h = S(QQ(1, 2) * (1 - y))
    M = matrix(S, 2, 2, [S(y + 1), h, h, S(QQ(1, 2) * (3 * y - 1))])
    @test at(M, -1) == matrix(QQ, 2, 2, [0, 1, 1, -2])
    @test at(M, 1) == matrix(QQ, 2, 2, [2, 0, 0, 1])
    D = diagonalize_via_congruence(M)
    @test iszero(D[1, 2]) && iszero(D[2, 1])
    for s in (1, -1)
        @test !iszero(det(at(D, s)))
        @test is_isomorphic_form(GWClass(at(D, s)), GWClass(at(M, s)))
    end
end

@testset "M2 Test 38 — multiplication matrix over the GF(4) tower" begin
    F4 = GF(2, 2)
    g = gen(F4)                                # g^2 + g + 1 == 0, M2's x
    @test iszero(g^2 + g + 1)
    Pk, (yv,) = polynomial_ring(F4, ["y"])
    K, _ = quo(Pk, ideal(Pk, [yv^2 + g * yv + 1]))
    N = multiplication_matrix(K, K(1 + g * yv))
    @test N == matrix(F4, 2, 2, [F4(1), g, g, 1 + g^2])   # M2: {{1, x}, {x, 1+x^2}}
end

@testset "M2 Test 39 — trace/norm over a quintic tower (domain substitute)" begin
    Ru, t = polynomial_ring(QQ, "t")
    NF, xnf = number_field(t^5 - t - 1, "x")   # see the Test 39 porting note above
    Py, (yv,) = polynomial_ring(NF, ["y"])
    K, _ = quo(Py, ideal(Py, [yv^3 + 3 * yv + 2]))
    a = K(1 + xnf * yv)
    N = multiplication_matrix(K, a)
    expected = matrix(NF, 3, 3,
        [NF(1), NF(0), -2 * xnf,
         xnf,   NF(1), -3 * xnf,
         NF(0), xnf,   NF(1)])                 # M2: {{1,0,-2x},{x,1,-3x},{0,x,1}}
    @test N == expected
    @test algebra_trace(K, a) == NF(3)         # M2: getTrace == 3_F
    @test algebra_norm(K, a) == det(N)         # M2: getNorm == det N
end

@testset "Transfer over QQ[x]/(x^5-x-1), M2 Test 40 input (consistency)" begin
    Rp, (x,) = polynomial_ring(QQ, ["x"])
    A, _ = quo(Rp, ideal(Rp, [x^5 - x - 1]))
    M = matrix(A, 3, 3,
        [A(1), A(3 * x^2 + 4 * x^4), A(8 * x^3 + 4),
         A(3 * x^2 + 4 * x^4), A(5), A(1),
         A(8 * x^3 + 4), A(1), A(7 * x^2 + 3 * x)])
    GQ = transfer_gw(GWClass(M))
    @test form_rank(GQ) == 15                     # rank 3 times [L:QQ] = 5
    # entry (5(i-1)+s, 5(j-1)+t) is Tr(M[i, j] b_s b_t) for b = 1, x, ..., x^4
    b = [A(x^m) for m in 0:4]
    G = gw_matrix(GQ)
    @test all(G[5 * (i - 1) + s, 5 * (j - 1) + t] == algebra_trace(A, M[i, j] * b[s] * b[t])
              for i in 1:3, j in 1:3, s in 1:5, t in 1:5)
    # trace form of L/QQ: Tr(x^m) = 5, 0, 0, 0, 4, 5, 0, 0, 4 for m = 0..8
    # (Newton's identities, then x^5 = x + 1)
    T = matrix(QQ, [5 0 0 0 4; 0 0 0 4 5; 0 0 4 5 0; 0 4 5 0 0; 4 5 0 0 4])
    @test det(G) == det(T)^3 * algebra_norm(A, det(M))
    # x^5 - x - 1 has one real root, at which M has signature 1; each pair of
    # complex embeddings contributes only hyperbolic planes
    @test form_signature(GQ) == 1
    # the transfer is the restriction of scalars of the quadratic space
    Rz, z = polynomial_ring(QQ, "z")
    K, r = number_field(z^5 - z - 1, "r")
    MK = map_entries(e -> evaluate(lift(e), [r]), M)
    V, _ = restrict_scalars(quadratic_space(K, MK), QQ)
    @test is_isomorphic_form(GQ, GWClass(gram_matrix(V)))
end

@testset "Transfer over GF(7)[x]/(x^3+6x^2+4), M2 Test 41 input (consistency)" begin
    k = GF(7)
    Rp, (x,) = polynomial_ring(k, ["x"])
    A, _ = quo(Rp, ideal(Rp, [x^3 + 6 * x^2 + 4]))   # irreducible: A is GF(7^3)
    M = matrix(A, 3, 3,
        [A(1), A(2), A(x),
         A(2), A(x^2 + 5), A(3 * x + 2),
         A(x), A(3 * x + 2), A(5)])
    G7 = transfer_gw(GWClass(M))
    @test form_rank(G7) == 9
    # trace form on 1, x, x^2: Tr(x^m) = 3, 1, 1, 3, 6 for m = 0..4 (Newton's
    # identities); its determinant 4 is a square, and N(det M) = 1
    T = matrix(k, [3 1 1; 1 1 3; 1 3 6])
    @test transfer_gw(GWClass(matrix(A, 1, 1, [A(1)]))) == GWClass(T)
    @test det(T) == k(4)
    @test algebra_norm(A, det(M)) == one(k)
    @test det(gw_matrix(G7)) == det(T)^3 * algebra_norm(A, det(M))
    # over a finite field, rank and discriminant classify forms
    @test is_isomorphic_form(G7, diagonal_form(k, (1, 1, 1, 1, 1, 1, 1, 1, 1)))
end

@testset "Transfer cross-checks (consistency)" begin
    Rp, (x,) = polynomial_ring(QQ, ["x"])
    A, _ = quo(Rp, ideal(Rp, [x^5 - x - 1]))
    # <1> goes to the trace form of A/QQ (Newton's identities, as above)
    T = matrix(QQ, [5 0 0 0 4; 0 0 0 4 5; 0 0 4 5 0; 0 4 5 0 0; 4 5 0 0 4])
    @test transfer_gw(GWClass(matrix(A, 1, 1, [A(1)]))) == GWClass(T)
    # the rank is multiplied by [A:QQ] = 5, and a diagonal form goes to the direct
    # sum of the transfers of its entries
    D = transfer_gw(GWClass(matrix(A, 2, 2, [A(x^4), A(0), A(0), A(x + 1)])))
    @test form_rank(D) == 10
    @test D == gw_direct_sum(transfer_gw(GWClass(matrix(A, 1, 1, [A(x^4)]))),
                             transfer_gw(GWClass(matrix(A, 1, 1, [A(x + 1)]))))
    # an entry of trace zero is no obstruction (Tr(x) = 0): a nondegenerate form
    # over a field transfers to a nondegenerate form
    Mx = matrix(A, 2, 2, [A(x), A(1), A(1), A(x^2)])
    @test form_rank(transfer_gw(GWClass(Mx))) == 10
    # well defined on classes: a congruent Gram matrix has an isomorphic transfer
    P = matrix(A, 2, 2, [A(1), A(x), A(0), A(1)])
    @test is_isomorphic_form(transfer_gw(GWClass(transpose(P) * Mx * P)),
                             transfer_gw(GWClass(Mx)))
    # <1> and <x^2> = <2> are the same class over QQ(sqrt 2), and so are their
    # transfers <2, 4> and <4, 8>
    B, _ = quo(Rp, ideal(Rp, [x^2 - 2]))
    t1 = transfer_gw(GWClass(matrix(B, 1, 1, [B(1)])))
    t2 = transfer_gw(GWClass(matrix(B, 1, 1, [B(x^2)])))
    @test t1 == diagonal_form(QQ, (2, 4))
    @test t2 == diagonal_form(QQ, (4, 8))
    @test is_isomorphic_form(t1, t2)
    # over QQ[t]/(t^2 - 1) = QQ x QQ, the sum of the specializations t = 1, t = -1
    St, (t,) = polynomial_ring(QQ, ["t"])
    E, _ = quo(St, ideal(St, [t^2 - 1]))
    beta = GWClass(matrix(E, 2, 2, [E(1), E(2), E(2), E(t)]))
    @test transfer_gw(beta) ==
        GWClass(matrix(QQ, [2 0 4 0; 0 2 0 4; 4 0 0 2; 0 4 2 0]))
    @test is_isomorphic_form(transfer_gw(beta),
        gw_direct_sum(GWClass(QQ[1 2; 2 1]), GWClass(QQ[1 2; 2 -1])))
    # 1 + t is a zero divisor (it maps to (2, 0)), so <1 + t> is degenerate on a
    # factor and has no transfer
    @test_throws ErrorException transfer_gw(GWClass(matrix(E, 1, 1, [E(1 + t)])))
end

@testset "Trace, norm and transfer over a quotient with lex ordering (consistency)" begin
    # QQ[x, y]/(x - y^2, y^4 - 2) is QQ(2^(1/4)); built with the lex ordering, its
    # standard monomials 1, y, y^2, y^3 are not those of the default ordering, and
    # the results must not depend on the ordering the quotient was built with
    S, (x, y) = polynomial_ring(QQ, ["x", "y"])
    I = ideal(S, [x - y^2, y^4 - 2])
    L, _ = quo(S, I; ordering = lex(S))
    @test algebra_trace(L, L(1)) == 4
    @test algebra_trace(L, L(x)) == 0              # Tr(2^(1/2))
    @test algebra_norm(L, L(y)) == -2              # N(2^(1/4)) = -2 from y^4 - 2
    Ld, _ = quo(S, I)
    @test multiplication_matrix(L, L(x + y)) == multiplication_matrix(Ld, Ld(x + y))
    # trace form on 1, x, y, xy, from Tr(y^m) = 4, 0, 0, 0, 8, 0, 0 for m = 0..6
    @test transfer_gw(GWClass(matrix(L, 1, 1, [one(L)]))) ==
        GWClass(matrix(QQ, [4 0 0 0; 0 8 0 0; 0 0 0 8; 0 0 8 0]))
end

@testset "transfer_gw over finite fields (consistency)" begin
    # A finite field L over its base field k is a finite étale k-algebra, and
    # transfer_gw takes Oscar's trace tr and basis basis(L). Each value is
    # checked against a route other than that one: the entries
    # absolute_tr(d b_s b_t) placed by hand on the powers b_s of the generator,
    # the étale algebra k[t]/(f) presenting L, whose transfer is built from
    # multiplication matrices, or the discriminant rule of
    # [KW17, Lemma 58, p. 29].
    F7 = GF(7)

    # GF(7^4) over GF(7). The base field is the object GF(7), and entry (s, t)
    # of the Gram matrix of tr<d> is absolute_tr(d b_s b_t) on the power basis
    # b_s = g^(s - 1) of the generator g.
    E = GF(7, 4)
    g = gen(E)
    power_basis = [g^(s - 1) for s in 1:4]
    for d in (one(E), g, g + 3, 2 * g^3 + g + 5)
        G = gw_matrix(transfer_gw(GWClass(matrix(E, 1, 1, [d]))))
        @test base_ring(G) === F7
        @test G == matrix(F7, 4, 4, [absolute_tr(d * power_basis[s] * power_basis[t])
                                     for s in 1:4 for t in 1:4])
    end

    # At rank 2, block (i, j) is absolute_tr(B[i, j] b_s b_t), and the étale
    # algebra F7[x]/(f) presenting GF(7^4), with f the defining polynomial of g,
    # gives the same matrix. An element is given by its coordinates c on the
    # power basis, in E and in the algebra.
    S, (x,) = polynomial_ring(F7, ["x"])
    A, _ = quo(S, ideal(S, [defining_polynomial(E)(x)]))
    in_E(c) = sum(F7(c[s]) * power_basis[s] for s in 1:4)
    in_A(c) = A(sum(F7(c[s]) * x^(s - 1) for s in 1:4))
    entry_11, entry_12, entry_22 = [1, 0, 0, 0], [3, 1, 0, 0], [0, 2, 0, 5]
    B_E = matrix(E, 2, 2, [in_E(entry_11), in_E(entry_12), in_E(entry_12), in_E(entry_22)])
    B_A = matrix(A, 2, 2, [in_A(entry_11), in_A(entry_12), in_A(entry_12), in_A(entry_22)])
    G = gw_matrix(transfer_gw(GWClass(B_E)))
    @test G == gw_matrix(transfer_gw(GWClass(B_A)))
    expected = zero_matrix(F7, 8, 8)
    for i in 1:2, j in 1:2, s in 1:4, t in 1:4
        expected[(i - 1) * 4 + s, (j - 1) * 4 + t] =
            absolute_tr(B_E[i, j] * power_basis[s] * power_basis[t])
    end
    @test G == expected

    # [KW17, Lemma 58, p. 29], for an extension F_{q^a}/F_q of odd characteristic
    # and a unit u of F_{q^a}: the discriminant of tr<u>, the determinant of a
    # Gram matrix up to squares, is a square in F_q exactly when a is odd and u
    # is a square, or a is even and u is not a square. Every unit for a <= 2 and
    # ten fixed units for a = 3, 4, over q = 5 and q = 7, one of each class
    # mod 4. GF(q, 1) is GF(q), its own base field, where the transfer is the
    # identity.
    for q in (5, 7), a in 1:4
        L = GF(q, a)
        units = a <= 2 ? [u for u in L if !is_zero(u)] : [gen(L)^e for e in 0:9]
        # squares and nonsquares both occur, so both cases of the rule are run
        @test any(is_square, units) && !all(is_square, units)
        for u in units
            G = gw_matrix(transfer_gw(GWClass(matrix(L, 1, 1, [u]))))
            @test base_ring(G) === GF(q)
            @test nrows(G) == a
            @test is_square(det(G)) == (isodd(a) == is_square(u))
        end
    end

    # A relative extension L = E(s), s^2 = o, of E = GF(49), made by
    # finite_field from a polynomial over E: the transfer lands over E, its base
    # field. On the basis 1, s, tr<1> is diag(Tr 1, Tr s^2) = diag(2, 2o), and
    # each transfer agrees with the étale algebra E[y]/(y^2 - o). Transferring
    # again reaches GF(7), along L/GF(7) of degree 4, where the rule of
    # [KW17, Lemma 58, p. 29] applies with a = 4.
    E = GF(7, 2)
    o = gen(E)
    @test !is_square(o)
    Ez, z = E["z"]
    L, s = finite_field(z^2 - o, "s")
    @test base_field(L) === E
    @test gw_matrix(transfer_gw(GWClass(matrix(L, 1, 1, [one(L)])))) ==
          matrix(E, 2, 2, [E(2), E(0), E(0), 2 * o])
    Ey, (y,) = polynomial_ring(E, ["y"])
    A, _ = quo(Ey, ideal(Ey, [y^2 - o]))
    for (c0, c1) in ((E(1), E(0)), (E(3), o), (o + 1, E(2)), (E(0), E(1)))
        u_L = L(c0) + L(c1) * s
        u_A = A(c0) + A(c1) * A(y)
        G = gw_matrix(transfer_gw(GWClass(matrix(L, 1, 1, [u_L]))))
        @test base_ring(G) === E
        @test G == gw_matrix(transfer_gw(GWClass(matrix(A, 1, 1, [u_A]))))
        down = gw_matrix(transfer_gw(transfer_gw(GWClass(matrix(L, 1, 1, [u_L])))))
        @test base_ring(down) === F7
        @test nrows(down) == 4
        @test is_square(det(down)) == !is_square(u_L)
    end

    # The same rule over the base GF(9), which is not a prime field: L = GF(9)(s)
    # with s^2 a nonsquare of GF(9), every unit, a = 2.
    E = GF(3, 2)
    o = gen(E)
    @test !is_square(o)
    Ez, z = E["z"]
    L, s = finite_field(z^2 - o, "s")
    for u in L
        is_zero(u) && continue
        G = gw_matrix(transfer_gw(GWClass(matrix(L, 1, 1, [u]))))
        @test base_ring(G) === E
        @test is_square(det(G)) == !is_square(u)
    end

    # GF(7) is its own base field in Oscar, and there the transfer is the
    # identity.
    @test base_field(F7) === F7
    beta = GWClass(matrix(F7, 2, 2, [1, 2, 2, 5]))
    @test transfer_gw(beta) == beta

    # Nemo's other finite field types, such as that of Native.GF(7, 2), are
    # refused by transfer_gw.
    @test_throws "FqField" transfer_gw(GWClass(matrix(Native.GF(7, 2), 1, 1, [1])))
    # Characteristic 2 is refused when the class is built.
    @test_throws "characteristic not 2" GWClass(matrix(GF(2, 2), 1, 1, [1]))
end

@testset "M2 Test 36 — unstable degrees over QQ (literal + class-level)" begin
    R, (x,) = polynomial_ring(QQ, ["x"])
    q = (x^5 - 6 * x^4 + 11 * x^3 - 2 * x^2 - 12 * x + 8) //
        (x^4 - 5 * x^2 + 7 * x + 1)
    Gdeg = global_unstable_A1_degree(q)
    M36 = matrix(QQ, [-68 38 11 -14 1; 38 -63 63 -29 7; 11 63 -84 39 -5;
                      -14 -29 39 -16 0; 1 7 -5 0 1])
    @test gw_matrix(Gdeg) == M36                    # M2 capture (literal)
    @test gw_scalar(Gdeg) == QQ(-53240)             # M2 capture
    @test is_isomorphic_form(Gdeg, GWuClass(M36, -53240))    # the M2 TEST assert
    deg1 = local_unstable_A1_degree(q, -1)
    deg2 = local_unstable_A1_degree(q, 1)
    deg3 = local_unstable_A1_degree(q, 2)
    @test gw_matrix(deg1) == matrix(QQ, [-5//27;;]) # M2 capture
    @test gw_matrix(deg2) == matrix(QQ, [-2;;])
    @test gw_matrix(deg3) == matrix(QQ, [0 0 11//3; 0 11//3 0; 11//3 0 0])
    @test gw_scalar(deg3) == QQ(-1331, 27)          # = det of the antidiagonal
    @test is_isomorphic_form(deg1, GWuClass(matrix(QQ, [-5//27;;])))   # M2 TEST
    @test is_isomorphic_form(deg2, GWuClass(matrix(QQ, [-2;;])))
    @test is_isomorphic_form(deg3, GWuClass(matrix(QQ, [0 0 11//3; 0 11//3 0; 11//3 0 0])))
    degSum = divisorial_sum([deg1, deg2, deg3], [-1, 1, 2])
    @test is_isomorphic_form(degSum, Gdeg)          # local-to-global (M2 TEST)
    @test gw_scalar(degSum) == QQ(-53240)           # M2 capture
end

@testset "M2 Test 37 — unstable degrees over GF(32003)" begin
    F = GF(32003)
    R, (x,) = polynomial_ring(F, ["x"])
    q = (x^2 + x - 2) // (3 * x + 5)
    Gdeg = global_unstable_A1_degree(q)
    @test gw_matrix(Gdeg) == matrix(F, [11 5; 5 3]) # M2 capture (literal)
    @test gw_scalar(Gdeg) == F(8)
    deg1 = local_unstable_A1_degree(q, -2)
    deg2 = local_unstable_A1_degree(q, 1)
    @test gw_matrix(deg1) == matrix(F, 1, 1, [inv(F(3))])        # M2: {{1/3}} = 10668
    @test gw_matrix(deg2) == matrix(F, 1, 1, [F(8) * inv(F(3))]) # M2: {{8/3}} = -10665
    @test is_isomorphic_form(Gdeg, GWuClass(matrix(F, [11 5; 5 3]))) # M2 TEST
    @test is_isomorphic_form(deg1, GWuClass(matrix(F, 1, 1, [inv(F(3))])))          # M2 TEST
    @test is_isomorphic_form(deg2, GWuClass(matrix(F, 1, 1, [F(8) * inv(F(3))])))   # M2 TEST
    degSum = divisorial_sum([deg1, deg2], [-2, 1])
    @test is_isomorphic_form(degSum, Gdeg)
end

@testset "Stable part of unstable degrees = stable degrees (independent of M2)" begin
    R, (x,) = polynomial_ring(QQ, ["x"])
    f = x^3 - x
    @test is_isomorphic_form(stable_part(global_unstable_A1_degree(f)),
                             global_A1_degree([f]))
    # simple root
    @test is_isomorphic_form(stable_part(local_unstable_A1_degree(f, 1)),
                             local_A1_degree([f], ideal(R, [x - 1])))
    # multiple root: x^2 at the origin
    @test is_isomorphic_form(stable_part(local_unstable_A1_degree(x^2, 0)),
                             local_A1_degree([x^2], ideal(R, [x])))
    # same over GF(7)
    k = GF(7)
    S7, (s,) = polynomial_ring(k, ["s"])
    @test is_isomorphic_form(stable_part(global_unstable_A1_degree(s^2 - 1)),
                             global_A1_degree([s^2 - 1]))
end

@testset "Error paths (M2 UnstableLocalGlobalDegrees.m2 source)" begin
    R, (x,) = polynomial_ring(QQ, ["x"])
    # not pointed: deg f <= deg g
    @test_throws ErrorException global_unstable_A1_degree((x + 1) // (x^2 + 1))
    # local degree at a non-root
    @test_throws ErrorException local_unstable_A1_degree((x^2 - 1) // (x + 2), 3)
    # root not in the base field
    @test_throws ErrorException local_unstable_A1_degree(x^2 - 1, GF(5)(1))
end
