```@meta
CurrentModule = MotivicHomotopy
```

# Forms over number fields

Over an absolute simple number field ``K`` (`AbsSimpleNumField`), the package
supports the form layer: construction and the ring operations, base change
from ``\mathbb{Q}``, invariants at the places of ``K``, isometry testing, the
anisotropic part and Witt decomposition, and the transfer to ``\mathbb{Q}``.
The degree functions are not available over ``K``.

The anisotropic part is computed with the algorithms of Koprowski and
Rothkegel [KR21], on top of the local theory of Koprowski and Czogała [KC18].

## Places

A finite place is a prime ideal of the maximal order, and an infinite place
is a place of `real_places(K)` or `infinite_places(K)`:

```julia
using Oscar, MotivicHomotopy

K, s = quadratic_field(2)
OK = maximal_order(K)
P2 = prime_decomposition(OK, 2)[1][1]     # the dyadic prime, ramified
sigma1, sigma2 = real_places(K)
```

Rational primes are not accepted as places of ``K``: pass a prime ideal
above the prime instead.

## Invariants at places

```julia
q = diagonal_form(K, (1, s, -3))

form_rank(q)                                  # 3
form_signatures(q)                            # [-1, 1], one per real place
form_signature(q, sigma1)                     # -1
signed_discriminant(q)                        # 3*sqrt(2), up to squares
relevant_primes(q)                            # the primes <2, sqrt(2)> and <3>
hasse_witt_invariant(q, P2)                   # -1
local_hilbert_symbol(s, -1, sigma1)           # -1
local_anisotropic_dimension(q, P2)            # 1
```

The global invariants are combinations of the local ones:

```julia
anisotropic_dimension(q)                      # 1
gw_witt_index(q)                              # 1
is_isotropic_form(q)                          # true
```

[`local_hilbert_symbol`](@ref) is computed at every finite place, including
dyadic places that are ramified over ``\mathbb{Q}_2``, and at the real and
complex places.

## Anisotropic part and Witt decomposition

```julia
anisotropic_part(q)                                   # <3*sqrt(2)>
sum_decomposition_string(gw_direct_sum(q, hyperbolic_form(K)))
                                                      # "2H + <3*sqrt(2)>"
```

Two things to know when computing anisotropic parts over ``K``:

- **The result is conditional on the generalized Riemann hypothesis** with
  the default settings, because the algorithms use Hecke's `class_group` and
  `sunit_group_fac_elem`, whose defaults assume it. Invariants that avoid the
  class group — rank, signatures, discriminants, Hilbert symbols, Hasse
  invariants, local and global anisotropic dimensions, and isometry testing —
  are unconditional.
- **Representatives are kept small, not normalized.** Over ``\mathbb{Q}``
  every square class has a canonical squarefree integer representative; over
  ``K`` there is none (the class group and the unit group leave choices open).
  The entries returned by [`anisotropic_part`](@ref),
  [`sum_decomposition`](@ref) and [`diagonal_class`](@ref) are kept small
  within their square classes, so two isomorphic forms may still print
  differently. Compare them with [`is_isomorphic_form`](@ref), never by
  their entries.

## Base change and transfer

[`gw_base_change`](@ref) maps a class over ``\mathbb{Q}`` to a class over
``K``, and [`transfer_gw`](@ref) maps a class over ``K`` to a class over
``\mathbb{Q}`` along the trace ``\text{Tr}_{K/\mathbb{Q}}``, multiplying the
rank by ``[K : \mathbb{Q}]``:

```julia
is_isotropic_form(gw_base_change(K, diagonal_form(QQ, (1, -2))))   # true
gw_matrix(transfer_gw(diagonal_form(K, (1,))))                     # [2 0; 0 4]
```

[`transfer_gw`](@ref) also accepts classes over relative and non-simple
number fields and over finite fields, transferring to their base field.

## Which algorithm computes what

| Function | Source |
|:---------|:-------|
| [`local_anisotropic_dimension`](@ref), [`anisotropic_dimension`](@ref) | [KC18], with the anisotropic dimensions at the places of ``K`` |
| [`anisotropic_part`](@ref), [`sum_decomposition`](@ref) | [KR21] Algorithms 1–8 and Observation 5.3 |
| [`local_hilbert_symbol`](@ref), [`hasse_witt_invariant`](@ref) | Hecke's `hilbert_symbol` and `hasse_invariant` ([Voi13] at dyadic places) |

The internal functions, one per numbered algorithm of [KR21], are listed on
the page [Koprowski–Rothkegel algorithms](@ref).
