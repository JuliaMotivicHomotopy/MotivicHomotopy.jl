```@meta
CurrentModule = MotivicHomotopy
```

# Version history

MotivicHomotopy.jl began as a Julia port of the Macaulay2 package
A1BrouwerDegrees. Its initial release consolidates the functionality of that
package's versions 1.1 and 2.0 into a single starting point; subsequent
releases listed below build on it.

- **v0.1.0** — based on versions 1.1 and 2.0 of the Macaulay2 package
  A1BrouwerDegrees. Implements the computation of local and global 𝔸¹-Brouwer
  degrees and of Grothendieck–Witt classes and their invariants; the
  computation of unstable local and global 𝔸¹-Brouwer degrees and manipulation
  of the unstable Grothendieck–Witt group; and the extension of
  Grothendieck–Witt class manipulations over fields to finite étale algebras
  over fields, including transfers along finite étale extensions. Developed by
  S. Atherton, N. Borisov, T. Brazelton, S. Dutta, F. Espino, T. Hagedorn,
  Z. Han, J. Lopez Garcia, J. Louwsma, Y. Luo, G. Ong, R. Sagayaraj, and
  A. Tawfeek.
- **v1.0.0** — first stable release. Raises the minimum supported versions to
  Oscar 1.8 and HomotopyContinuation 2.22, and reorganizes the manual into
  task-based pages. The API is that of v0.1.0, with the following corrections,
  the first of them breaking.
  - For a finite étale algebra ``L/k``, [`transfer_gw`](@ref) now returns the
    transfer along the trace ``\text{Tr}_{L/k}``, which sends a form of rank
    ``n`` over ``L`` to a form of rank ``n[L : k]``; v0.1.0 returned a form of
    rank ``n``, the traces of the entries of a diagonalization.
  - Over ``\mathbb{Q}``, [`anisotropic_part`](@ref), and with it
    [`sum_decomposition`](@ref) and [`sum_decomposition_string`](@ref), no
    longer returns a form of the wrong rank for some forms of anisotropic
    dimension at least 3.
  - The unstable degrees over ``\mathbb{C}`` ([`global_unstable_A1_degree`](@ref)
    and [`local_unstable_A1_degree`](@ref) with HomotopyContinuation input)
    now normalize by the leading coefficient of the numerator, as the exact
    computation does; for a numerator that is not monic the scalar was off by
    a power of that coefficient.
  - Over an étale algebra that is not a field, [`diagonalize_via_congruence`](@ref),
    and with it [`diagonal_class`](@ref), no longer scales by a pivot that is
    a zero divisor, which made the result degenerate on a factor of the
    algebra.
  - Over a quotient ring built with a monomial ordering other than the
    default, [`multiplication_matrix`](@ref), [`algebra_trace`](@ref) and
    [`algebra_norm`](@ref) no longer return wrong values.
  - [`sum_decomposition_string`](@ref) works over finite fields that are not
    prime fields. [`divisorial_sum`](@ref) accepts classes over distinct
    finite fields of the same order, as [`gw_direct_sum`](@ref) does.
    [`hyperbolic_form`](@ref) and [`pfister_form`](@ref) accept finite étale
    algebras, and [`diagonal_form`](@ref) over `Float64` accepts rationals.
    [`local_algebra_basis`](@ref) rejects an ideal that is not prime, and
    [`padic_valuation`](@ref) a modulus that is not prime.
- **v1.1.0** — quadratic forms over number fields, and certified computation
  over ``\mathbb{R}`` and ``\mathbb{C}``. Non-breaking.
  - Classes over an absolute simple number field ``K``
    (`AbsSimpleNumField`): construction, the ring operations,
    [`diagonal_class`](@ref) and [`gw_base_change`](@ref) from
    ``\mathbb{Q}`` to ``K``.
  - Invariants at the places of ``K``: [`form_signatures`](@ref) and
    [`form_signature`](@ref) at a real place, [`local_hilbert_symbol`](@ref)
    and [`hasse_witt_invariant`](@ref) at finite and infinite places,
    [`local_anisotropic_dimension`](@ref), [`relevant_primes`](@ref), and
    [`signed_discriminant`](@ref), which is also new over ``\mathbb{Q}`` and
    finite fields.
  - Over ``K``: [`anisotropic_dimension`](@ref), [`gw_witt_index`](@ref),
    the isotropy predicates, [`is_isomorphic_form`](@ref), and
    [`anisotropic_part`](@ref), [`sum_decomposition`](@ref) and
    [`sum_decomposition_string`](@ref) by the algorithms of Koprowski and
    Rothkegel [KR21].
  - [`transfer_gw`](@ref) accepts classes over number fields (absolute,
    relative and non-simple) and over finite fields, and transfers them to
    the base field along the trace.
  - The keyword `certify = true` on the functions that decide from
    floating-point input — the unstable degrees over ``\mathbb{C}`` and the
    form layer on `Matrix{Float64}` / `Matrix{ComplexF64}` Gram matrices —
    reads the input exactly and computes every decision exactly over
    ``\mathbb{Q}`` or ``\mathbb{Q}(i)`` (see [Certified computation](@ref)).
    The default, `certify = false`, leaves every computation unchanged.
  - New exports: `form_signatures`, `gw_base_change`,
    `local_anisotropic_dimension`, `local_hilbert_symbol`,
    `signed_discriminant`.
  - The manual is organized into a guide, a reference by task, internals,
    a bibliography and the version history, and its pages have new
    addresses.
