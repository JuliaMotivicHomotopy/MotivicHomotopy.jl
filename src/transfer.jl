# Port of M2 Code/GWTransfer.m2: transferGW — the transfer GW(L) -> GW(k) along a
# finite étale algebra L/k, induced by the trace Tr_{L/k}: L -> k. The transferred
# Gram matrix is built from the Gram matrix over L itself, not from a
# diagonalization, so nothing has to be inverted in L, which need not be a field.
# (The GWClass constructor has already checked that L is finite étale.) A number
# field or a finite field over its base field is a finite étale algebra too, and
# is transferred with Oscar's trace and basis.

"""
    transfer_gw(beta::GWClass)

The image of a Grothendieck–Witt class over a finite étale algebra ``L/k``, or
over a number field or a finite field ``L`` with base field ``k``, under the
transfer map ``\\text{GW}(L) → \\text{GW}(k)`` induced by the trace
``\\text{Tr}_{L/k} : L → k``. A form ``β`` on ``L^n`` is sent to the form
``(v, w) \\mapsto \\text{Tr}_{L/k}(β(v, w))`` on ``L^n`` regarded as a
``k``-vector space, so the rank is multiplied by ``[L : k]``. For example,
``⟨a⟩`` is sent to the scaled trace form ``(x, y) \\mapsto \\text{Tr}_{L/k}(axy)``,
of rank ``[L : k]``.

The Gram matrix is written in the ``k``-basis ``e_i b_s`` of ``L^n``, with ``b``
running fastest, where ``e_1, …, e_n`` is the standard basis of ``L^n`` and
``b_1, …, b_d`` are the standard monomials of ``L`` in the order used by
[`multiplication_matrix`](@ref): its ``(i, j)`` block is
``(\\text{Tr}_{L/k}(β_{ij} b_s b_t))_{s,t}``. Its determinant is
``\\det(T)^n N_{L/k}(\\det β)``, where ``T = (\\text{Tr}_{L/k}(b_s b_t))_{s,t}`` is
the trace form of ``L/k``.

For a number field ``L`` the basis ``b`` is Hecke's `basis(L)` over the base
field ``k``, which is ``\\mathbb{Q}`` for an absolute field. For a simple field
``L = k(a)`` it is the power basis ``1, a, …, a^{d-1}``, so the result is the same
matrix as for the algebra ``k[t]/(f)`` presenting ``L``, with ``f`` the defining
polynomial of ``a``. Any number field is accepted, relative or non-simple
included; the other functions of the package reject non-simple fields because
their computations need a simple one, and the transfer does not.

For a finite field ``L`` of Oscar's type `FqField`, ``k`` is `base_field(L)`
and ``\\text{Tr}_{L/k}`` is Oscar's `tr`. For ``L = \\mathbb{F}_{p^d}`` made by
`GF(p, d)`, or by `finite_field` from a polynomial over ``\\mathbb{F}_p``, the
base field is the prime field ``\\mathbb{F}_p``, the object `GF(p)`. For an
extension made by `finite_field` from a polynomial over a finite field ``E``
that is not a prime field, the base field is ``E`` and the transfer lands over
``E``; transferring again continues down the tower. The basis ``b`` is
`basis(L)`, the power basis ``1, a, \\ldots, a^{d-1}`` of the generator ``a`` of
``L`` over ``k``, so again ``L = k(a)`` gives the matrix of ``k[t]/(f)``. Oscar
takes the prime field ``\\mathbb{F}_p`` as its own base field, and there the
transfer is the identity. Classes in characteristic ``2`` are refused when they
are built, and Nemo's other finite field types, such as those of
`Native.GF(p, d)`, are refused here.

!!! note
    The transferred form is nondegenerate exactly when ``\\det β`` is a unit of
    ``L``, which always holds when ``L`` is a field. When ``L`` is a product of
    fields and ``\\det β`` is a zero divisor, ``β`` is degenerate on a factor of
    ``L``, and `transfer_gw` errors.

# Examples

Over ``L = \\mathbb{Q}[t]/(t^2 - 1) \\cong \\mathbb{Q} \\times \\mathbb{Q}`` the
transfer is the sum of the specializations at ``t = 1`` and ``t = -1``:

```julia-repl
julia> S, (t,) = polynomial_ring(QQ, ["t"]);

julia> A, _ = quo(S, ideal(S, [t^2 - 1]));

julia> beta = GWClass(A[A(1) A(2); A(2) A(t)]);

julia> transfer_gw(beta)
[2   0   4   0]
[0   2   0   4]
[4   0   0   2]
[0   4   2   0]

julia> is_isomorphic_form(transfer_gw(beta), gw_direct_sum(GWClass(QQ[1 2; 2 1]), GWClass(QQ[1 2; 2 -1])))
true
```

Over a number field the transfer goes to the base field. On ``\\mathbb{Q}(\\sqrt 2)``
with basis ``1, \\sqrt 2`` the trace form is ``\\mathrm{diag}(2, 4)``, and
``⟨3 + 5\\sqrt 2⟩`` goes to that form times multiplication by ``3 + 5\\sqrt 2``:

```julia-repl
julia> Qx, x = QQ["x"];

julia> K, a = number_field(x^2 - 2, "a");

julia> transfer_gw(GWClass(matrix(K, 1, 1, [3 + 5a])))
[ 6   20]
[20   12]
```

Over the finite field ``\\mathbb{F}_{49} = \\mathbb{F}_7(\\sqrt 3)`` the transfer
goes to ``\\mathbb{F}_7``. On the basis ``1, \\sqrt 3`` the trace form is
``\\mathrm{diag}(2, 6)``, and ``\\langle 1 + \\sqrt 3\\rangle`` goes to that form times
multiplication by ``1 + \\sqrt 3``. Its determinant ``4`` is a square, as
[KW17, Lemma 58, p. 29] gives for an extension of even degree and an element
that is not a square: the norm of ``1 + \\sqrt 3`` is ``-2``, which is not a
square in ``\\mathbb{F}_7``, so ``1 + \\sqrt 3`` is not a square in
``\\mathbb{F}_{49}``.

```julia-repl
julia> F7x, x = GF(7)["x"];

julia> E, r = finite_field(x^2 - 3, "r");

julia> beta = transfer_gw(GWClass(matrix(E, 1, 1, [1 + r])))
[2   6]
[6   6]

julia> gw_base_field(beta) === GF(7)
true

julia> det(gw_matrix(beta))
4
```

# References

- [KW17] J. L. Kass and K. Wickelgren, *An arithmetic count of the lines on a
  smooth cubic surface*, Compositio Math. 157 (2021), 677–709,
  arXiv:1708.01175. Lemma and page numbers refer to arXiv version 1.

See also [`algebra_trace`](@ref), [`algebra_norm`](@ref), [`GWClass`](@ref).
"""
function transfer_gw(alpha::GWClass)
    Alg = gw_algebra(alpha)
    Alg isa MPolyQuoRing ||
        error("transferGW requires a class over a finite étale algebra, a number " *
              "field, or a finite field of Oscar's type FqField")
    kk = coefficient_ring(base_ring(Alg))
    M = gw_matrix(alpha)
    n = nrows(M)
    # det M is a unit exactly when multiplication by it is invertible
    iszero(algebra_norm(Alg, det(M))) &&
        error("the determinant of the form is a zero divisor in the algebra, " *
              "so its transfer is degenerate")
    mons = reverse(monomial_basis(Alg))   # the basis of multiplication_matrix
    d = length(mons)
    T = matrix(kk, [algebra_trace(Alg, mons[s] * mons[t]) for s in 1:d, t in 1:d])
    G = zero_matrix(kk, n * d, n * d)
    for j in 1:n, i in 1:j
        # Tr(M[i, j] b_s b_t) is entry (s, t) of T times multiplication by M[i, j]
        TM = T * multiplication_matrix(Alg, M[i, j])
        for s in 1:d, t in 1:d
            G[(i - 1) * d + s, (j - 1) * d + t] = TM[s, t]
            G[(j - 1) * d + t, (i - 1) * d + s] = TM[s, t]
        end
    end
    GWClass(G)
end

# A number field or a finite field L over its base field k is a finite étale
# k-algebra as well. Oscar computes Tr_{L/k} with tr and supplies the basis b of
# L over k, which for a simple number field and for a finite field is the power
# basis, so L = k(a) gives the matrix of k[t]/(f). For a finite field, k is
# base_field(L): the prime field for GF(p, d), the field E for an extension
# finite_field(f) with f over E, and the prime field itself for the prime field,
# where b = [1] and the transfer is the identity. L is a field, so det(beta) is
# a unit and the transfer is nondegenerate.
function transfer_gw(alpha::GWClass{<:MatElem{<:Union{NumFieldElem, FqFieldElem}}})
    M = gw_matrix(alpha)
    L = base_ring(M)
    kk = base_field(L)
    n = nrows(M)
    b = basis(L)
    d = length(b)
    G = zero_matrix(kk, n * d, n * d)
    for j in 1:n, i in 1:j, s in 1:d, t in 1:d
        # entry (s, t) of block (i, j) is Tr(M[i, j] b_s b_t)
        entry = tr(M[i, j] * b[s] * b[t])
        G[(i - 1) * d + s, (j - 1) * d + t] = entry
        G[(j - 1) * d + t, (i - 1) * d + s] = entry
    end
    GWClass(G)
end
