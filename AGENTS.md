# TenferroSci.jl

## Julia modules

Give each Rust crate that TenferroSci.jl exposes its own Julia submodule.
Derive the submodule name from the actual Cargo package name in PascalCase,
dropping a leading `tsci-` prefix for `tsci-*` core crates (for example,
`tsci-optimize` maps to `Optimize`, `tsci-integrate` maps to `Integrate`, and
`tenferro-krylov` maps to `TenferroKrylov`).

| Rust crate | Julia submodule | Example |
| --- | --- | --- |
| `tsci-specials` | `TenferroSci.Specials` | `using TenferroSci.Specials: gamma` |
| `tsci-optimize` | `TenferroSci.Optimize` | `using TenferroSci.Optimize: minimize` |
| `tsci-interpolate` | `TenferroSci.Interpolate` | `using TenferroSci.Interpolate: aaa` |
| `tsci-integrate` | `TenferroSci.Integrate` | `using TenferroSci.Integrate: quad` |
| `tenferro-krylov` | `TenferroSci.TenferroKrylov` | `using TenferroSci.TenferroKrylov: eigsolve` |
| `tenferro-special` | `TenferroSci.TenferroSpecial` | `using TenferroSci.TenferroSpecial: lgamma, vjp` |

Place each submodule's entry file at `src/crates/<Submodule>.jl`. If its
implementation spans multiple files, keep the supporting files in
`src/crates/<Submodule>/`. Include the entry files from `src/TenferroSci.jl`.

Define crate-specific Julia APIs in the corresponding submodule. Export the
functions users should get from `using TenferroSci.<Submodule>`, and keep the
existing top-level API by importing the same bindings into `TenferroSci`.
Keep the generated RustCall bindings internal to the package.

## Updating upstream

When updating to a new revision of tenferro-sci-rs or binding a new upstream
crate, use the [upstream update skill](.agents/skills/updating-tenferro-sci-rs/SKILL.md).
