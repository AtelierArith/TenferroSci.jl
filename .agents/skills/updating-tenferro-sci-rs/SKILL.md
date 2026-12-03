---
name: updating-tenferro-sci-rs
description: Update TenferroSci.jl to a new tenferro-sci-rs revision, including Cargo pins, RustCall compatibility, and Julia submodules for newly supported upstream crates. Use when asked to follow upstream or add support for one of its crates.
---

# Update tenferro-sci-rs in TenferroSci.jl

1. Read the repository's `AGENTS.md` for Julia module naming and API compatibility. Resolve the requested revision against the upstream repository. For a latest-version request, check for release tags and use the default branch's current commit when there is no release. Compare with the exact revision in `rust/tenferro_sci_ffi/Cargo.toml`.
2. Inspect the upstream workspace members, package names, features, and API changes in the bound crates. Determine whether the request includes exposing newly added crates. Check the minimum Rust version and compatibility with the RustCall.jl version and the `rustcall_julia_macros` release used by the facade.
3. Update the upstream Cargo dependencies together to the same exact Git revision. Preserve features required by existing Julia APIs, including `specials/xprec` for double-double support. Refresh `Cargo.lock` with Cargo and review the resolved dependency changes.
4. Adapt the Rust facade and Julia API to the upstream changes. For newly supported crates, add concrete bindings through the existing facade and give each crate the Julia submodule specified by the naming rule in `AGENTS.md`. Preserve callers' existing top-level imports and document how to use the new APIs.
5. Run `cargo fmt --check` and `cargo clippy --locked --release -- -D warnings` from `rust/tenferro_sci_ffi`. Run `julia --project -e 'using Pkg; Pkg.test()'` from the repository root. Exercise the public Julia entry points for added crates, including imports from their submodules. Report the pinned revision, the available APIs, and verification results. Create upstream Issues or PRs when requested and supported by a reproducible finding.
