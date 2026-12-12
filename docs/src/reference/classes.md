```@meta
CurrentModule = MotivicHomotopy
```

# Classes and ring operations

Constructing stable and unstable classes, their accessors, and combining
them with the Grothendieck–Witt ring operations (orthogonal sum and tensor
product) and the divisorial sum of unstable local degrees. GW classes form a
**semiring**: sums and products exist, formal differences do not, and
``⟨-1⟩ ⊗ β`` is the opposite form rather than an additive inverse.

```@autodocs
Modules = [MotivicHomotopy]
Pages   = ["gw_classes.jl", "gwu_classes.jl"]
```
