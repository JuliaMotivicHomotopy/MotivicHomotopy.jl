```@meta
CurrentModule = MotivicHomotopy
```

# MotivicHomotopy.jl

```@docs
MotivicHomotopy
```

## Installation

```julia
using Pkg
Pkg.add("MotivicHomotopy")
```

The development version, from the `dev` branch, can be installed with

```julia
Pkg.add(url="https://github.com/JuliaMotivicHomotopy/MotivicHomotopy.jl", rev="dev")
```

The documentation is published for both: [stable](https://JuliaMotivicHomotopy.github.io/MotivicHomotopy.jl/stable/)
is built from `main`, which holds the released code, and [dev](https://JuliaMotivicHomotopy.github.io/MotivicHomotopy.jl/dev/)
from the `dev` branch.

## Quick start

```julia
using Oscar, MotivicHomotopy

# The A¹-degree of z ↦ z² : rank 2 (complex degree), signature 0 (real degree)
S, (x,) = polynomial_ring(QQ, ["x"])
beta = global_A1_degree([x^2 + 1])
form_rank(beta), form_signature(beta)        # (2, 0)

# Local degrees sum to the global degree
S, (x, y) = polynomial_ring(QQ, ["x", "y"])
f = [x^3 - x^2 - y, y]
d1 = local_A1_degree(f, ideal(S, [x - 1, y]))
d2 = local_A1_degree(f, ideal(S, [x, y]))
is_isomorphic_form(global_A1_degree(f), gw_direct_sum(d1, d2))   # true

# Witt decomposition of a form
sum_decomposition_string(GWClass(QQ[1 2 3; 2 4 5; 3 5 6]))       # "H + <1>"

# Forms over a number field: invariants at places and the anisotropic part
K, s = quadratic_field(-7)
q = diagonal_form(K, (1, 1, 1, 1))          # anisotropic at the dyadic places
anisotropic_dimension(q)                     # 4
is_isomorphic_form(anisotropic_part(q), q)   # true

P = prime_decomposition(maximal_order(K), 2)[1][1]
local_anisotropic_dimension(q, P)            # 4   (the completion at P is Q₂)
local_hilbert_symbol(-1, -1, P)              # -1
```

The *unstable* degrees compute numerically over ``\mathbb{C}`` when given
`HomotopyContinuation` expressions (the stable degrees are exact everywhere —
over ``\mathbb{C}`` they are just the identity form of the algebra dimension):

```julia
import HomotopyContinuation; HomotopyContinuation.@var x
global_unstable_A1_degree((x-1)*(x-2)*(x-3), (x-1)*(x-4))                 # scalar -1.9999999999999987…
global_unstable_A1_degree((x-1)*(x-2)*(x-3), (x-1)*(x-4); certify=true)   # scalar -2.0 exactly
```

With `certify = true` the floating-point coefficients are read as the exact
rationals they are and the computation is exact; see
[Certified computation](@ref).

## How this manual is organized

- **Guide** — how to work with the package:
  [Conventions and base fields](@ref) states what `==` means, how names are
  chosen, and what is computed over each base field;
  [Forms over number fields](@ref) explains places, invariants at places and
  the anisotropic part over a number field, with a worked example;
  [Certified computation](@ref) describes the `certify = true` keyword, which
  makes the decisions on floating-point input exact.
- **Reference** — every exported function, grouped by task:
  [Classes and ring operations](@ref),
  [Building and decomposing forms](@ref),
  [Invariants and classification](@ref),
  [Étale algebras and transfer](@ref), [Arithmetic methods](@ref)
  (Hilbert symbols and valuations), and
  [Computing A¹-Brouwer degrees](@ref).
- **Internals** — [Koprowski–Rothkegel algorithms](@ref) lists the internal
  functions implementing the algorithms of [KR21], one per numbered
  algorithm, for readers of the source.
- [Bibliography](@ref) collects the cited literature, and
  [Version history](@ref) lists the changes in each release.
