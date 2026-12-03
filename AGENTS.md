# TenferroSci.jl

## Julia modules

Give each Rust crate that TenferroSci.jl exposes its own Julia submodule.
Derive the submodule name from the actual Cargo package name in PascalCase
(for example, `minimize` maps to `Minimize`).

| Rust crate | Julia submodule | Example |
| --- | --- | --- |
| `specials` | `TenferroSci.Specials` | `using TenferroSci.Specials: gamma` |
| `minimize` | `TenferroSci.Minimize` | `using TenferroSci.Minimize: minimize` |
| `interpolate` | `TenferroSci.Interpolate` | `using TenferroSci.Interpolate: aaa` |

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
