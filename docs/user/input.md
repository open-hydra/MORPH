# Input File Basics

The driver reads its settings from `input.ini` in the directory it runs in, with the FiNeR parser, into a registry of
keys built the way FUSS builds its own (`src/app/config/Register_Morph.f90`): every key is declared once with its
section, name, target variable, default, description, allowed values and whether it is required.

## Syntax

```ini
; -----------------------------------------------------------------------------
;  A comment header: lines starting with ; ! or # are comments
; -----------------------------------------------------------------------------

[MORPH-Time]
dt    = 1.0e-3          ; an inline comment after a value
steps = 20

[MORPH-Motion]
law = translation
vel = 0.75 -0.5 0.25    ; a vector key: exactly three values
```

- A section starts with `[name]`; each option is `key = value`.
- Lines starting with `;`, `!` or `#` are comments, and `;` starts an inline comment after a value.
- As in every hydra INI file, no comment line contains `=`.
- A vector key (`vel`, `amp`, `kx`, `ky`, `kz`, `nodeshift-vel`, `nodeshift-bump-vel`) takes exactly three values,
  separated by blanks.
- A logical key takes `.true.` or `.false.`.

---

## Sections read by the driver

| Section | Content | Keys |
|---------|---------|------|
| `[MORPH-IO]` | The mesh read and written, its format, the GCL log, the snapshots, the step lines | [registry](reference/registry.md#morph-io) |
| `[MORPH-Time]` | Start time, step and number of steps | [registry](reference/registry.md#morph-time) |
| `[MORPH-Motion]` | The motion law and its parameters, the GCL tolerance | [registry](reference/registry.md#morph-motion) |

Only `[MORPH-*]` sections are read. Every other section of the file (those of a FUSS case, or of the pre-processing
tools) is left alone. `[MORPH-Motion]` keeps the names of FUSS's `[FUSS-MeshMotion]` keys, with the same meaning and
defaults; the `nodeshift-*` keys are the driver's own. `[MORPH-IO]` and `[MORPH-Time]` belong to the driver.

The [Parameter Registry](reference/registry.md) lists every key with its default and allowed values.

---

## Checks

The driver reads the whole file, runs the checks below, and reports what they found, one line per check, before it
stops with exit status 1. A key that is not set takes its default.

| Check | Refused | Message |
|-------|---------|---------|
| The file | `input.ini` missing in the working directory | `[ERROR] input.ini not found in the working directory` |
| Unknown keys | A key of a `[MORPH-*]` section that nothing registered: a misspelt key cannot fall back to its default without a word | `[ERROR] unknown option in input.ini: [MORPH-Motion] velocity` |
| Repeated sections | A `[MORPH-*]` section given twice (FiNeR would keep the first only) | `[ERROR] repeated section in input.ini: [MORPH-IO]` |
| String lengths | A text value longer than its variable (FiNeR would cut it without a message) | `[ERROR] value too long in input.ini: ...` |
| Values that cannot be read | A number or logical that does not convert, or a value count that does not match: one for a scalar, three for a vector (FiNeR would keep the default, or assign the leading elements only) | `[ERROR] bad value in input.ini: [MORPH-Motion] vel has 2 value(s), 3 expected` |
| Required keys | `mesh-in`, `dt` or `steps` not set | `[ERROR] Required parameter not set: dt` |
| Rules | A number out of its rule (`> 0`, `>= 0`, `>= 1`), a text not in its allowed list | `[ERROR] dt must be > 0`, `[ERROR] law must be one of: ...` |

The checks of unknown keys, repeated sections, lengths and readings name every key they catch, separated by ` ; `;
the check of the required keys and of the rules names the first key that fails. Text values are compared with their
allowed list as written: `law = Static` is refused.

The rules of the registry are checked on scalar keys only; as in FUSS, the registry checks no rule on a vector key,
so the `>= 0` rule of `amp` is not enforced.

A few values are checked later, by the library, when the run starts (exit status 1, the message prefixed by
`[ERROR] [MORPH-Motion] run:`):

- `nodeshift-block` must name a block of the mesh, `1..nblocks`;
- `nodeshift-face` must be `1..6`;
- `smooth-omega` must be below 2.

```text
[ERROR] [MORPH-Motion] run: nodeshift block 4 is not a block of the domain, 1..3
[ERROR] [MORPH-Motion] run: smooth omega  2.000E+00 must be below 2 (0 selects 2/(1 + sin(pi/N)))
```

The other checks of the run (a mesh that cannot be read, a step that MORPH refuses, a GCL residual above
`gcl-tolerance`) are described in [Run a Case](run-a-case.md).
