```@meta
CurrentModule = MotivicHomotopy
```

# Koprowski–Rothkegel algorithms

The anisotropic part over a number field ([`anisotropic_part`](@ref) and
[`sum_decomposition`](@ref) over an `AbsSimpleNumField`) is computed by the
algorithms of [KR21]. Each numbered algorithm is one internal function, named
after it, whose comments carry the paper's step numbers in order, so that the
function can be read side by side with the paper. Where the code departs from
the printed algorithm, a comment at that point states what the paper does,
what the code does instead, and why.

These functions are internal: their names begin with an underscore, they are
not exported, and their signatures may change in any release.

| [KR21] | Purpose | Function | Source file |
|:-------|:--------|:---------|:------------|
| Algorithm 1 | an ``\mathbb{F}_2``-basis of the ``S``-singular elements ``E_S`` | [`_kr_algorithm_1`](@ref) | `nf_singular_elements.jl` |
| Algorithm 2 | an element with prescribed signs at the real places | [`_kr_algorithm_2`](@ref) | `nf_signs.jl` |
| Algorithm 3 | a totally positive element with prescribed congruences | [`_kr_algorithm_3`](@ref) | `nf_signs.jl` |
| Algorithm 4 | prescribed signs and local squares at ``S`` | [`_kr_algorithm_4`](@ref) | `nf_signs.jl` |
| Algorithm 5 | reduction step for ``\dim_a ≥ 4`` | [`_kr_algorithm_5`](@ref) | `nf_anisotropic_part.jl` |
| Algorithm 6 | reduction step for ``\dim_a = 3``, non-real ``K`` | [`_kr_algorithm_6`](@ref) | `nf_anisotropic_part.jl` |
| Algorithm 7 | reduction step for ``\dim_a = 3``, formally real ``K`` | [`_kr_algorithm_7`](@ref) | `nf_anisotropic_part.jl` |
| Algorithm 8 | the binary anisotropic part, ``\dim_a = 2`` | [`_kr_algorithm_8`](@ref) | `nf_anisotropic_part.jl` |
| Observation 5.3 | the anisotropic part when ``\dim_a = 1`` | [`_kr_observation_5_3`](@ref) | `nf_anisotropic_part.jl` |
| §5 | the driver that chains the steps | [`_anisotropic_part_nf`](@ref) | `nf_anisotropic_part.jl` |

Every function that adds ``⟨-α⟩`` to a form goes through [`_kr_extend`](@ref),
which checks the signed discriminant of the result.

The invariants these algorithms read — Hilbert symbols and Hasse invariants
at places, the signed discriminant and the set ``S`` of a fixed
diagonalization — are in `nf_invariants.jl`; the real embeddings with
isolating intervals and the elements ``η_i`` of Algorithm 2 are in
`nf_arithmetic.jl`; the local and global anisotropic dimensions are in
`nf_anisotropic_dimension.jl`.

## Sign conditions and congruences

```@docs
_kr_algorithm_1
_kr_algorithm_2
_kr_algorithm_3
_kr_algorithm_4
```

## Reduction steps

```@docs
_kr_extend
_kr_algorithm_5
_kr_algorithm_6
_kr_algorithm_7
```

## The binary and unary cases

```@docs
_kr_algorithm_8
_kr_observation_5_3
```

## The driver

```@docs
_anisotropic_part_nf
```
