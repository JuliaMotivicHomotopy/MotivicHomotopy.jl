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
| finite étale algebra over a field | quotient ring `k[x_1, …, x_n]/I` | exact; classes, ring operations, diagonalization and transfer |
| ``\mathbb{R}`` | `Matrix{Float64}` Gram matrices; pass `Float64` where a base field is expected | floating point |
| ``\mathbb{C}`` | `Matrix{ComplexF64}` Gram matrices; pass `ComplexF64` where a base field is expected | floating point |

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
- Characteristic 2 is not supported.

## Equality and isomorphism

- **`==` is literal Gram-matrix equality.** Mathematical equality in
  ``\text{GW}(k)`` is tested by [`is_isomorphic_form`](@ref).
- Degree Gram matrices are expressed in a standard-monomial basis; an
  equivalent form in another basis is the same class, so compare with
  [`is_isomorphic_form`](@ref) rather than entrywise.

## Classes form a semiring

[`GWClass`](@ref) values form a **semiring**, as in the Macaulay2 package:
sums ([`gw_direct_sum`](@ref), `+`) and products
([`gw_tensor_product`](@ref), `*`) exist, but formal differences do not.
There is no negation, subtraction or unary minus. ``⟨-1⟩ ⊗ β`` is the
*opposite form* (all signs flipped), not an additive inverse:
``β ⊕ (⟨-1⟩ ⊗ β)`` is hyperbolic, not zero.

## Names

The package defines no methods on Oscar's generic functions. Where the natural
name of an operation is already an Oscar export, the package uses a distinct
name:

- [`gw_matrix`](@ref), not `gram_matrix`; [`gw_witt_index`](@ref), not
  `witt_index`;
- [`form_rank`](@ref), [`form_signature`](@ref) for the invariants of a form;
- [`algebra_trace`](@ref), [`algebra_norm`](@ref) for the trace and norm of an
  étale algebra.
