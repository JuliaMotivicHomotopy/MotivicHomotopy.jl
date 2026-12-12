```@meta
CurrentModule = MotivicHomotopy
```

# Conventions and base fields

## Base fields

Which arithmetic runs is determined by the base field of the input.

| Base field | Representation | Computation |
|:-----------|:---------------|:------------|
| ``\mathbb{Q}`` | `QQ` | exact |
| ``\mathbb{F}_q``, ``q`` odd | `GF(p)`, `GF(p, d)`, `finite_field(...)` | exact |
| number field ``K`` | `AbsSimpleNumField` (`quadratic_field`, `number_field(f)`, `Hecke.rationals_as_number_field()`) | exact; forms only, see [Forms over number fields](@ref) |
| finite étale algebra over a field | quotient ring `k[x_1, …, x_n]/I` | exact; classes, ring operations, diagonalization and transfer |
| ``\mathbb{R}`` | `Matrix{Float64}` Gram matrices; pass `Float64` where a base field is expected | floating point; exact with `certify = true` |
| ``\mathbb{C}`` | `Matrix{ComplexF64}` Gram matrices; pass `ComplexF64` where a base field is expected | floating point; exact with `certify = true` |

- The ``\mathbb{A}^1``-Brouwer degrees ([`global_A1_degree`](@ref),
  [`local_A1_degree`](@ref) and the unstable variants) are computed exactly
  from polynomials over ``\mathbb{Q}`` or over a finite field of odd
  characteristic.
- Over ``\mathbb{R}``, the degree functions direct you to compute over
  ``\mathbb{Q}`` and base-change the result.
- Over ``\mathbb{C}`` a form is determined by its rank, so the stable degrees
  are the identity form of the algebra dimension. The *unstable* degrees,
  which carry a ``k^×``-scalar, are computed numerically from
  `HomotopyContinuation` expressions.
- Functions that decide from floating-point input accept `certify = true`,
  which reads the input exactly and computes every decision exactly over
  ``\mathbb{Q}`` or ``\mathbb{Q}(i)``; see [Certified computation](@ref).
- Non-simple number fields (`number_field([f, g])`) are rejected with an
  error naming the fix: convert with `simple_extension(K)` first.
- Characteristic 2 is not supported.

## Equality and isomorphism

- **`==` is literal Gram-matrix equality.** Mathematical equality in
  ``\text{GW}(k)`` is tested by [`is_isomorphic_form`](@ref).
- Degree Gram matrices are expressed in a standard-monomial basis; an
  equivalent form in another basis is the same class, so compare with
  [`is_isomorphic_form`](@ref) rather than entrywise.
- Over a number field, simplified representatives are kept small but are not
  canonical: two isomorphic forms may print differently (see
  [Forms over number fields](@ref)).

## Classes form a semiring

[`GWClass`](@ref) values form a **semiring**, as in the Macaulay2 package:
sums ([`gw_direct_sum`](@ref), `+`) and products
([`gw_tensor_product`](@ref), `*`) exist, together with the integer multiple
`n * beta` and the tensor power `beta^n`, but formal differences do not. There
is no negation, subtraction or unary minus. ``⟨-1⟩ ⊗ β`` is the *opposite
form* (all signs flipped), not an additive inverse:
``β ⊕ (⟨-1⟩ ⊗ β)`` is hyperbolic, not zero.

## Names

The package defines no methods on Oscar's generic functions. Where the natural
name of an operation is already an Oscar export, the package uses a distinct
name:

- [`gw_matrix`](@ref), not `gram_matrix`; [`gw_witt_index`](@ref), not
  `witt_index`; [`gw_base_change`](@ref), not `base_change`;
- [`form_rank`](@ref), [`form_signature`](@ref) for the invariants of a form;
- [`algebra_trace`](@ref), [`algebra_norm`](@ref) for the trace and norm of an
  étale algebra.

## Invariants

- [`signed_discriminant`](@ref) is ``(-1)^{n(n-1)/2} a_1 ⋯ a_n`` ([KR21] §2);
  over a number field it is well defined only up to squares.
- [`hasse_witt_invariant`](@ref) computes the **Hasse** invariant
  ``∏_{i<j}(a_i, a_j)_v`` ([Lam05] V.3), the invariant of Hecke's
  `hasse_invariant`. Hecke's `witt_invariant` is normalized differently.
- Places of a number field are passed as prime ideals of the maximal order or
  as infinite places, never as rational primes.
