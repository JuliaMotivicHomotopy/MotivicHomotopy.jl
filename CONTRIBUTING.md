# Contributing to MotivicHomotopy.jl

## Branches and pull requests

- `dev` is the development branch. Open pull requests against `dev`. Between
  releases `dev` runs ahead of `main`. Its documentation is published at
  `/dev`.
- `main` holds the released code. A release brings `main` up to date with
  `dev` through a pull request from `dev` into `main`, and is registered from
  `main`. Its documentation is published at `/stable`.

## Versioning

MotivicHomotopy.jl follows Semantic Versioning as interpreted by Julia's package
manager, and versions the package's public Julia API — not the maturity of the
underlying mathematics, which it inherits from the Macaulay2 package it is based
on.

Version 1.0.0 marks the Julia API as stable. From 1.0.0 on:

- MAJOR.MINOR.PATCH → MAJOR.MINOR.(PATCH+1): non-breaking — bug fixes and
  internal changes that do not alter the public API.
- MAJOR.MINOR.PATCH → MAJOR.(MINOR+1).0: non-breaking — new features that
  leave the existing public API intact.
- MAJOR.MINOR.PATCH → (MAJOR+1).0.0: breaking changes to the public API.

Increments must be standard (the General registry requires it): bump exactly one
component by one, and never skip numbers. Any release that breaks the public API
must carry release notes that say so (mention "breaking").

The 0.x series (v0.1.0) preceded the stable API. Releasing 1.0.0 promises that
subsequent breaking changes will require 2.0.0.

### Relationship to A1BrouwerDegrees

MotivicHomotopy.jl has its own version lineage, independent of the Macaulay2
package A1BrouwerDegrees from which it originates. Its v0.1.0 consolidates the
functionality of that package's versions 1.1 and 2.0 as a single starting point;
this states provenance, not version inheritance. The M2 package's numbers are
not continued here.

### Keeping versions in sync

The version field in Project.toml is the single source of truth. Update the
"Version history" page of the documentation (`docs/src/history.md`) in the same
change that bumps it, so the two never drift.

## Naming conventions

To avoid clobbering or silently extending generic functions owned by Oscar or
Base, the package uses distinct, descriptive names for its own operations rather
than overloading existing generics. The rule is uniform: the package extends no
Oscar generic, and the only Base methods it defines are the standard interface
methods `==`, `hash`, and `show` plus the documented operator aliases `+` and
`*`, all on the package's own types (`GWClass` / `GWuClass`) — never on foreign
types.

Names used in place of generics that would otherwise collide include
`algebra_trace`, `algebra_norm`, `form_rank`, `form_signature`, and `gw_matrix`
(the Gram matrix of a Grothendieck–Witt class — named `gw_matrix` rather than
extending Oscar's `gram_matrix`). When adding functionality, prefer a distinct
name over a method on an Oscar/Base generic, even where extending the generic
would be type-safe.

## Documentation conventions

Mathematical notation follows the convention of the source package. In
docstrings, all mathematics is written as LaTeX inside double backticks;
Unicode glyphs (𝔸¹, ℚ, ...) are used only in code comments, not in docstrings.
In documentation pages, inline math uses double backticks and display math uses
fenced math blocks; the dollar-sign delimiters are not used.

## Where documentation goes

The manual's sources are in `docs/src`, and its sidebar is the `pages` list in
`docs/make.jl`. Each category of the sidebar is a folder:

- `guide/` — how to use the package. Conventions that hold throughout, and one
  page for each feature that needs explanation or worked examples beyond its
  docstrings (a new kind of base field, a new mode of computation).
- `reference/` — the docstrings of the exported functions, one page per task.
  Each page collects docstrings with an `@autodocs` block whose `Pages` list
  names source files. A new source file goes in the `Pages` list of the page
  for its task; if a file also holds docstrings that belong on another page,
  list its exported functions by name in a `@docs` block instead.
- `internals/` — internal functions that implement the algorithms of a paper,
  one page per paper, in the order and numbering of the paper. Create the
  category with its first page.

Outside the folders:

- `index.md` is the Home page: installation, a quick start, and "How this
  manual is organized", which names every page.
- `references.md` is the bibliography. Every citation key used in a docstring
  or a source comment has an entry there.
- `history.md` is the version history (see "Keeping versions in sync").

To add a page, put it in its folder, add it to `pages` in `docs/make.jl` under
its category, and add it to "How this manual is organized" on the Home page.
Pages link to each other by heading, with `[Heading](@ref)`, not by file path.

The build fails if an exported name has no docstring in the manual
(`checkdocs = :exports`). Build the manual locally, as described in the README,
before opening a pull request that changes it.
