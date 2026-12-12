```@meta
CurrentModule = MotivicHomotopy
```

# Certified computation

Forms over ``\mathbb{R}`` and ``\mathbb{C}`` are given by `Matrix{Float64}`
and `Matrix{ComplexF64}` Gram matrices, and the unstable degrees over
``\mathbb{C}`` by polynomials with floating-point coefficients. By default,
the decisions made from such input — a rank, the sign of a pivot, whether two
roots coincide — use floating-point arithmetic and tolerances, as in the
Macaulay2 package.

Every function that makes a decision from floating-point input accepts the
keyword `certify::Bool = false`. With `certify = true` the input is read
exactly and every decision is computed in exact arithmetic.

## What is certified

Every `Float64` is an exact dyadic rational, and every `ComplexF64` an exact
Gaussian rational. With `certify = true`:

- every discrete output — rank, multiplicity, signature counts, the sign of the
  determinant, whether a scalar is a root, the isometry verdict — is exactly
  correct for the input read that way, computed over ``\mathbb{Q}`` or
  ``\mathbb{Q}(i)`` with no floating-point arithmetic and no tolerances;
- a returned scalar is the correctly rounded (nearest) floating-point value of
  the exact scalar.

Nothing is certified about the real-world quantities that the floating-point
values approximate: values that are close but not bit-equal are distinct.

On exact base fields (``\mathbb{Q}``, finite fields, number fields) the
keyword is accepted and changes nothing, because those computations are
always exact.

## Which functions accept `certify`

- The unstable degrees over ``\mathbb{C}``: [`global_unstable_A1_degree`](@ref)
  and [`local_unstable_A1_degree`](@ref) on `HomotopyContinuation`
  expressions.
- The form layer on floating-point Gram matrices: construction of
  [`GWClass`](@ref) and [`GWuClass`](@ref), [`form_rank`](@ref),
  [`form_signature`](@ref), [`anisotropic_dimension`](@ref),
  [`gw_witt_index`](@ref), [`is_anisotropic_form`](@ref),
  [`is_isotropic_form`](@ref), [`anisotropic_part`](@ref) and
  [`is_isomorphic_form`](@ref).

## Example

```julia
import HomotopyContinuation; HomotopyContinuation.@var x
f = (x - 1) * (x - 2) * (x - 3)
g = (x - 1) * (x - 4)

gw_scalar(global_unstable_A1_degree(f, g))                  # -1.9999999999999987 + 3.3e-15im
gw_scalar(global_unstable_A1_degree(f, g; certify = true))  # -2.0 + 0.0im, exactly

H = [1 / (i + j - 1) for i in 1:12, j in 1:12]              # the 12×12 Hilbert matrix
form_rank(H)                                                # 11, from the singular values
form_rank(H; certify = true)                                # 12, exact
```

## When certification refuses

With `certify = true` a function raises an error instead of returning a
result that is not faithful to the exact input:

- the input contains `NaN` or `Inf`;
- the exact scalar of the result would round to zero or to infinity;
- for the degrees over ``\mathbb{C}``: reading the coefficients exactly and
  clustering the numerically computed roots within `linear_tolerance`
  disagree on a discrete decision (the rank, whether the point is a root, or
  its multiplicity). The error shows both readings. Pass a smaller
  `linear_tolerance` to separate nearby roots, or a larger one to merge the
  numerical cluster of a repeated root (a fivefold root's cluster is about
  ``10^{-3}`` wide, far beyond the default ``10^{-6}``), until the two
  readings agree.

## Tolerances that remain

In [`is_isomorphic_form`](@ref) on unstable classes over ``\mathbb{R}`` or
``\mathbb{C}``, the comparison of the ``k^×``-scalars keeps its
`linear_tolerance` under `certify = true`: two floating-point scalars carry
the rounding of however they were produced, for example by
[`divisorial_sum`](@ref), so exact equality would separate classes that are
equal. `certify` applies to the comparison of the stable parts.
