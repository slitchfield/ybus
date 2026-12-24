# Publishing checklist

The roadmap to a first release of the workspace's Rust crates on crates.io, at 0.1.0. Each
unchecked item in phases P1 to P5 is sized to be one commit, except P5's first four, which are the
release's own steps, done by hand. Phase P0's decisions were made with the maintainer on
2026-11-10, the release tool on 2026-11-11, and the release workflow's name on 2026-11-22.

## Goals

1. **Publish the Rust crates:** the sparse matrices, the interior-point solvers, the power flow
   and the experimental GPU path, under one `ybus_` family of names.
2. **Releases that are checked before they happen.** A CI job packages and builds every crate as
   crates.io would, and semver checks run before each release.
3. **Out of scope:** `ybus_ffi`. A C library has little use on crates.io; it will be
   distributed as a built library and header when its ABI policy reaches 1.0
   ([`FfiChecklist.md`](FfiChecklist.md)). Python wheels wait for phase F7 there too.

**Conventions carried over from the earlier roadmaps:** one commit per checklist item, on `dev/`
branches, with the PR's description as its report.

## What crates.io requires

- **A free name.** Names are first come, first served, and `-` and `_` count as the same
  character. crates.io's policy discourages publishing placeholder crates just to hold a name.
- **A `description` and a `license`**, as an SPDX expression, or a `license-file`.
- **Every dependency on crates.io**, optional ones included. A path dependency must also give a
  `version`, which is what the published manifest keeps, so crates are published in dependency
  order.
- **A package of at most 10 MB**, compressed.
- **Published versions are permanent.** A version can be yanked, which stops new lockfiles from
  choosing it, but not replaced. Deletion is possible only shortly after a first publish, and
  only for crates no one depends on.
- **Conventions, not rules:** a README, keywords and categories, docs that build on docs.rs, the
  license texts in the package, and semver. Under Cargo's rules a 0.x crate's breaking change
  bumps the minor version (0.1 to 0.2), and anything else bumps the patch.

## Where the crates stand

As of `main` at `cc1990e` (2026-11-22), after P0 to P4 and the documentation pass (#96):

| Crate | Name on crates.io | Package | State |
|---|---|---|---|
| `ybus_sparse` | free | 36 files, 426.6 KiB (113.5 KiB compressed) | Ready: the dry run packages it and builds it from its package |
| `ybus_ipm` | free | 19 files, 190.3 KiB (56.1 KiB compressed), with `LICENSE-MIPS` | Ready |
| `ybus_cuda` | free | 15 files, 126.9 KiB (36.3 KiB compressed) | Ready, experimental |
| `ybus_powerflow` | free | 26 files, 454.8 KiB (120.8 KiB compressed) | Ready |
| `ybus_ffi` | free | none | Stays unpublished (`publish = false`) |

- **Each package** holds its sources, README, license texts, `AI-DISCLAIMER.md` and Cargo's
  generated files, and nothing else.
- **The names** were checked through crates.io's API on 2026-11-22, `ybus` included.
- **Everything is at 0.1.0,** from `[workspace.package]`, and every path dependency gives that
  `version`.
- **The state before P0** (the crates' old names, a taken `interior-point`, and no manifests,
  READMEs or docs.rs metadata) is in this file's history.

## Phase P0: Decisions

- [x] **Decide** which crates to publish. Decided (2026-11-10): every crate but `ybus_ffi`, which
      keeps `publish = false`.
- [x] **Decide** the names. Decided (2026-11-10): one family, prefixed `ybus_`, with the
      underscores the workspace's crates already use:

      | Now | Published as |
      |---|---|
      | `sparse_mat` | `ybus_sparse` |
      | `interior_point` | `ybus_ipm` |
      | `powerflow` | `ybus_powerflow` |
      | `ybus_cuda` | `ybus_cuda` |

      The prefix marks the crates as one project, as `bevy_` and `polars-` do. It also avoids
      the taken `interior-point` and confusion with `power_flow`. Each crate's directory is
      renamed to match, so a path always names its crate. The plain name `ybus` stays
      unclaimed, since crates.io discourages holding names. A crate that re-exports the family
      can take it later.
- [x] **Decide** whether the experimental GPU path is published. Decided (2026-11-10): yes.
      `ybus_cuda` and `ybus_powerflow`'s `cuda` feature go out at 0.1.0, described as
      experimental, with breaking changes expected.
- [x] **Decide** what `ybus_powerflow`'s package holds. Decided (2026-11-10): the reference
      CSVs and the benchmark material stay out.
      - **Out:** `tests/data`, MATPOWER's results, which are also its data's second channel of
        redistribution; `benches/`; and the survey examples that produce `docs/benchmarks/`'s
        records.
      - **Also out:** the tests, which compare against those results and the fetched cases, so
        they couldn't run from the package anyway.
- [x] **Decide** the first version. Decided (2026-11-10): 0.1.0, with breaking changes expected
      in the 0.x releases that follow, each a minor bump.
- [x] **Decide** how releases are checked. Decided (2026-11-10): a CI job that dry-runs the
      publish of every crate, and semver checks before each release.
- [x] **Decide** the release tool, and whether the crates share one version. Decided
      (2026-11-11): `release-plz`, with one version for all four crates. The comparison is in
      [Release tooling](#release-tooling) below.
      - **The first release is published by hand** with plain Cargo. The maintainer works through
        that first-time workflow before `release-plz` is set up.
      - **`release-plz` runs every release after it,** once the crates exist and trusted
        publishing can be linked to them.

## Phase P1: Names

Each rename covers:
- the package and its directory
- every `use` and dependency on it in the workspace, `ybus_ffi` included
- the scripts, `check.sh`, CI, `deny.toml` and the live docs: the READMEs, `LongTermGoals.md`
  and the roadmaps still open

The completed roadmaps and the dated benchmark records keep the names they were written with,
and the root README notes the renames once.

- [x] Rename `sparse_mat` to `ybus_sparse`.
      - **`scripts/profile_summary.py`** matches each crate's frames under its old name too, so a
        profile recorded before the renames gives the same stage table.
      - **`rustfmt` re-sorted the imports** that the new name moved.
      - **`ybus_sparse/README.md`'s relative links** still resolve, since the directory depth
        is unchanged. P2 makes them absolute.
- [x] Rename `interior_point` to `ybus_ipm`, with `LICENSE-MIPS`'s list of files.
      - **Also renamed:** `AI-DISCLAIMER.md`'s account of the MIPS port, and the MIPS
        reference generator's output path (`scripts/generate-mips-reference.sh` and
        `generate_mips_reference.m`).
      - **`profile_summary.py`** finds the solvers' frames for its KKT assembly stage under
        either name. An old AC profile's stage table is unchanged.
- [x] Rename `powerflow` to `ybus_powerflow`. This includes `ybus_ffi`'s docs, header comment
      and `-p` flags. The C API's names don't change.
      - **The C library:** `ybus.h`, regenerated by cbindgen 0.29.4, changes in three comments
        only, and `symbols.txt` not at all.
      - **Kept:** `powerflow-ffi` in `LongTermGoals.md` and `FfiChecklist.md`, the name the
        long-term goal once suggested, which the checklist quotes.
      - **`profile_summary.py`** strips `ybus_powerflow::` before `powerflow::`, since the old
        name is a suffix of the new one.

## Phase P2: Manifests and licenses

- [x] Shared dependencies through `[workspace.dependencies]`: each workspace crate once, with
      both `path` and `version`, so the published manifests get versions. Members use
      `ybus_sparse.workspace = true`. The one version all four share moves to
      `[workspace.package]`, as `version.workspace = true` in each. Shared `homepage` and
      `documentation` fields go there too, where they apply to every crate.
      - **Also shared:** `rayon`, which `ybus_sparse` and `ybus_powerflow` both use.
      - **`ybus_ffi`** depends on the workspace entries too, but keeps its own `version`.
      - **No `homepage` or `documentation`:** the repository is the homepage, which crates.io
        advises against repeating, and an unset `documentation` links each crate to its own
        docs.rs page.
      - **`deny.toml`** no longer allows wildcard path dependencies, since every one now has a
        version.
- [x] Metadata for each published crate: its description reviewed for crates.io's search
      results, up to five keywords, and categories from crates.io's list of slugs.
      - `ybus_cuda`'s description says it's experimental.
      - `publish = false` comes off the four crates, so the dry run in P4 can cover them.
        Publishing itself stays a manual step until P5.
      - **Categories:** `mathematics` and `science` for all four, with `algorithms` for
        `ybus_ipm`, `simulation` for `ybus_powerflow` and `hardware-support` for `ybus_cuda`.
      - **The descriptions** say what each crate computes, so a search result can be judged
        without opening it. `ybus_sparse`'s now names LDLᵀ, which it gained in O4.
      - **The packages:** `cargo package --workspace --exclude ybus_ffi` packages all four and
        builds each against the others' packages, as crates.io would. `ybus_powerflow`'s is
        still 182 files until P3's `include` list.
- [x] A README for each crate. `ybus_ipm`, `ybus_powerflow` and `ybus_cuda` don't have one.
      Each says what the crate does, its status, a short example, and links back to the
      repository. Every link is absolute, `ybus_sparse`'s three relative ones included, since a
      README is shown on crates.io and, for `ybus_sparse`, as its docs.rs front page.
      - **The examples are doc tests,** as `ybus_sparse`'s already were: each crate's `lib.rs`
        includes its README under `#[cfg(doctest)]`. `ybus_cuda`'s is `no_run`, compiled but not
        run, so `cargo test --doc` never touches a GPU; its GPU tests cover the same calls.
      - **`ybus_powerflow`'s example** parses a three-bus case from text, so it needs no files.
      - **`ybus_sparse`'s README** also loses its stale lines: the `git` dependency (now
        `"0.1"`), MSRV 1.87 (now 1.88) and the power flow "being built". Its license links were
        relative too, so six links in all are now absolute.
      - **The READMEs aren't the crate docs yet:** P3 writes those front pages.
- [x] License files in each package, the way `ybus_sparse` links `LICENSE-MIT` and
      `LICENSE-APACHE` to the root's.
      - **`ybus_ipm`'s license** becomes `(MIT OR Apache-2.0) AND BSD-3-Clause`, since its MIPS
        port is under MIPS's license. It ships `LICENSE-MIPS`.
      - **`AI-DISCLAIMER.md`** goes in each package too, linked the same way, since the root
        README cites it.
      - **The links are symlinks,** which `cargo package` stores as the files they point to:
        each package holds the license texts, not links.
      - **`deny.toml`** allows BSD-3-Clause for `ybus_ipm` alone, as an exception, since
        cargo-deny checks the workspace's own crates once they're publishable. A dependency
        under that license still needs its own decision.
      - **The root README's license section** gives `ybus_ipm`'s license too.

## Phase P3: Package contents and docs.rs

- [x] An `include` list for each crate, so a package holds what builds and documents the
      library and nothing else: `src/`, `Cargo.toml`, the README and the license files.
      - **`ybus_powerflow`:** without `tests/`, `benches/` or `examples/`, as P0 decided.
      - **`ybus_cuda`:** `src/kernels.cu`, which `include_str!` compiles in, is under `src/`.
      - **Targets whose files are left out:** Cargo drops them from the published manifest, with
        a warning for each. ~~The item makes the package warning-free.~~ Decided (2026-11-13):
        the warnings are accepted, since they can't be avoided without shipping the tests.
        - **Why there are more than planned:** `cargo package` writes every target into the
          published manifest explicitly, so a test it discovered on its own warns just as a
          declared `[[bench]]` does. That's 58 warnings, not 11: 12 for `ybus_sparse`, 6 for
          `ybus_ipm`, 2 for `ybus_cuda` and 38 for `ybus_powerflow` (27 tests, 8 examples and 3
          benches). Cargo 1.99 has no setting that silences them.
        - **Why not ship the tests where they'd run:** a package then holds code no user of the
          library builds, and `ybus_powerflow`'s would still warn. Moving the tests, benches and
          examples into unpublished crates would make every package warning-free, at the cost
          of moving them and the paths to their data.
        - **What it means for P4:** the Package job fails on errors, not on these warnings.
          Refined in P4 (2026-11-16): any other kind of warning fails it.

      | Crate | Files | Size | Compressed | Was (P2) |
      |---|--:|--:|--:|--:|
      | `ybus_sparse` | 35 | 351.4 KiB | 94.5 KiB | 48 files, 155.5 KiB |
      | `ybus_ipm` | 17 | 124.4 KiB | 36.6 KiB | 25 files, 50.0 KiB |
      | `ybus_cuda` | 14 | 94.9 KiB | 27.9 KiB | 17 files, 32.6 KiB |
      | `ybus_powerflow` | 25 | 360.8 KiB | 97.0 KiB | 186 files, 332.5 KiB |

      Each count includes the four files cargo adds: `Cargo.toml` as published, the original as
      `Cargo.toml.orig`, `Cargo.lock` and `.cargo_vcs_info.json`.
      - **The patterns start with `/`,** anchored at the package root. Without the slash,
        `README.md` also matched `tests/data/matpower-reference/README.md`, as a `.gitignore`
        pattern would.
- [x] docs.rs: `[package.metadata.docs.rs]` with `all-features = true`, and labels on the
      feature-gated items (`rayon`, `serde`, `cuda`), so a reader sees what each one needs.
      These need nightly's `doc_cfg`, behind `--cfg docsrs` so stable builds don't see it. The
      item builds the docs as docs.rs would, `ybus_cuda` included, and fixes what breaks.
      - **The labels:** nightly's `doc_cfg` labels an item gated directly by `#[cfg(feature)]`
        on its own, such as `par_solve_outages`, the `Gpu` re-export and `PowerflowError::Gpu`.
        Items inside a gated private module carry `#[cfg_attr(docsrs, doc(cfg(...)))]`: the
        `rayon` products and `serde` impls in `ybus_sparse`, and `DcStudy::gpu` and
        `DcSensitivity::gpu`.
      - **One target,** `x86_64-unknown-linux-gnu`, since no API differs by platform.
        `ybus_ipm` and `ybus_cuda` have no features, but carry the same metadata.
      - **Checked:** `cargo +nightly rustdoc -p <crate> --lib --all-features -- --cfg docsrs
        -D warnings`, with `DOCS_RS=1`, builds all four with nothing to fix, `ybus_cuda`
        included, since CUDA is loaded at run time. The generated pages label every gated
        item. The nightly was rustc 1.102.0-nightly (2026-11-12). P4's advisory Docs job
        repeats this check on every PR and every push to `main`.
- [x] A front page for each crate: crate-level docs with a short example that runs as a doc
      test, and for `ybus_powerflow` and `ybus_ipm` a guide to their modules.
      - **Each front page** has an example, then a guide. `ybus_sparse` also lists its
        features, `ybus_ipm` says which solver to choose, and `ybus_powerflow` says where to
        start: one solve, or a model kept for many.
      - **The examples are shorter than the READMEs':** a two-bus case for `ybus_powerflow`,
        and a bounded QP whose multiplier is checked for `ybus_ipm`.
      - **`ybus_cuda`'s example is `no_run`,** like its README's.
      - **The roadmap mentions are now links,** so they resolve on docs.rs.
      - **Checked:** each crate's docs build on stable with `-D warnings` and on nightly as
        docs.rs builds them, and every example passes as a doc test.

## Phase P4: Release checks in CI

- [x] A **Package** CI job: `cargo publish --workspace --dry-run`, run by
      `scripts/check-package.sh`, which also runs locally.
      - What it does: packages every publishable crate, then builds each from its package, in
        dependency order, as crates.io would.
      - **Before the first release,** unpublished crates resolve against a local registry of
        the ones packaged before them. Tried on a scratch copy of `main`, with versions added
        to the path dependencies: all four crates packaged and built, in 26 s on the
        maintainer's laptop.
      - **`ybus_ffi`** is skipped through its `publish = false`, with no `--exclude` needed.
      - ~~**Packaging warnings** fail the job.~~ Decided (2026-11-16): the job fails on errors,
        and on any warning but two accepted kinds. Each is matched in full, as cargo 1.99 words it:
        - `ignoring test|example|benchmark … not included in the published package`, P3's 58
        - `aborting upload due to dry run`, once for each crate
        - **Added after 0.1.0's publish (2026-11-22):** `crate ybus_<name>@<version> already
          exists on crates.io index`, once for each crate. `main` keeps the published version
          until the next release bumps it, so the job failed on every crate once 0.1.0 was out.
          The dry run still packages and builds each crate; a real publish refuses an existing
          version anyway.

        Anything else, such as `manifest has no description`, fails it.
      - **Found:**
        - Cargo says "benchmark", not "bench", which the script's first run caught.
        - **CI colours cargo's output:** `dtolnay/rust-toolchain` sets `CARGO_TERM_COLOR=always`.
          On the PR's first run, the colour codes hid every `warning:` line from the filter, so
          it counted no accepted warnings, and would have passed any other warning too. The
          script now passes `--color never`. It also fails if it finds none of the dry run's
          own notices, so output it can't read fails the check instead of passing it.
        - **A license file left out of `include` isn't caught.** With an SPDX `license`, cargo
          doesn't look for the files. That was tried on a scratch worktree, along with a
          removed `description`, which failed the script as it should.
        - **It stays out of `check.sh`:** it rebuilds each crate from its package. That takes
          8 s locally with the dependencies cached, and longer from cold.
        - The script uses `--locked`, so a `Cargo.lock` out of date fails it, as it would fail
          the publish.
- [x] A **Docs** CI job that builds each crate's docs as docs.rs does, run by
      `scripts/check-docsrs.sh`, which also runs locally. Added to P4 (2026-11-16), from P3's
      check by hand.
      - **What it runs:** P3's command for each of the four crates, on nightly, with
        `--target-dir target/docsrs` so the stable build in `target/` stays as it is.
      - **Advisory,** decided (2026-11-16): the job has `continue-on-error`, so it reports a
        broken label or intra-doc link without failing the run. A change in nightly can break
        it with nothing changed here, and that mustn't block an unrelated PR.
      - **Not in `check.sh`,** which needs only stable.
- [x] **Semver checks** with `cargo-semver-checks`, against each crate's last published version.
      Decided (2026-11-16): a policy now, with no job until there's a baseline.
      - **Required before each release:** a release isn't published until the check passes
        for the version it bumps to. `docs/Releasing.md` states the rule.
      - **Where it runs:** in release-plz's release PR, once P5 sets it up. A release by hand
        before then runs `cargo semver-checks --workspace` first.
      - **At 0.x,** a minor bump (0.1 to 0.2) is the breaking one, and a patch bump must break
        nothing. With one shared version, a break in any crate bumps all four.
      - **A per-PR job,** reporting without failing, isn't added yet. Before 0.1.0 it would
        have nothing to compare against. It's decided once the baseline exists. A failing one
        would fail every intended break between releases.
      - **What it misses:** it catches breaks in the API's signatures and types, not in
        behaviour. A behaviour change, such as F4's to `DcModel::study`, still needs a person to
        mark it in the version and the changelog.
      - **When it starts:** it needs a published baseline, so it starts with the first
        release after 0.1.0.
- [x] A changelog, `CHANGELOG.md` in Keep a Changelog's form, with 0.1.0's entry written by hand.
      `release-plz` writes the entries after it. ~~How they're laid out across the four crates is
      settled with its configuration in P5.~~ Decided (2026-11-16): one file at the root.
      - **One entry per release,** since the crates share one version, with a subsection for
        each crate it changes. P5 points release-plz's configuration at this one file.
      - **0.1.0's entry** lists what each crate does, from its README and front page, and
        marks `ybus_cuda` experimental. Its date stays `YYYY-MM-DD` until the release, when
        `docs/Releasing.md` has it filled in.
      - **Its links** point to the `v0.1.0` tag that P5 creates, so they don't resolve until
        then.
      - **Not in the packages:** the `include` lists are unchanged. crates.io links to the
        repository, where the changelog is.
- [x] [`docs/Releasing.md`](Releasing.md), the guide to P5's first release by hand, step by step:
      - the account and token
      - the dry run, the publish, the tag and the GitHub release
      - the checks afterwards
      - linking trusted publishing

      The maintainer corrects it while working through those steps. It gains `release-plz`'s
      routine once that's set up.
      - **It opens with the rules for every release:** the CI jobs pass, the semver check
        passes from the second release on, and the changelog has the entry.
      - **Also covered:**
        - checking that the four names are still free (none was taken on 2026-11-16)
        - filling in the changelog's date
        - a token limited to `publish-new` and `ybus_*`, with a short expiry
        - what to do if the publish stops partway
      - **Checked:** each command's flags against `cargo publish --help`, `cargo login --help`
        and `gh release create --help`. None of the publishing steps was run.
      - **Left to P5:** the release workflow's file name, which trusted publishing needs, and
        the routine for releases after 0.1.0.

## Phase P5: The first release

The maintainer does the account, publish, trusted-publishing and checking items by hand,
following [`docs/Releasing.md`](Releasing.md), as the first-time workflow to learn before
anything automates it. `release-plz` is set up after them.

- [x] **Re-checked before the release** (2026-11-22), against `main` at `cc1990e`:
      - **The names** are all still free ("Where the crates stand").
      - **The dry run** (`scripts/check-package.sh`) packages and builds all four crates.
        Cargo 1.99 is installed, past the 1.90 that `cargo publish --workspace` needs.
      - **CI** passed on `main`'s merges through `d338097` (#95). `cc1990e`'s run, #96's merge,
        was still in progress; Releasing.md's step 1 requires `main` green before publishing.
      - **Changed since P4,** and covered by the dry run:
        - `ybus_cuda` gained `GpuLdlt` (cuDSS, loaded at run time), with `libloading` as a
          direct dependency, ISC, which `deny.toml` already allows.
        - `ybus_powerflow` gained the `cudss_kkt` example, which its package leaves out with
          the other examples.
      - **The documentation pass (#96)** brought the READMEs, the crates' front pages, the
        changelog, the AI disclaimer and `LICENSE-MIPS` up to date.
      - **Left for release day,** in `Releasing.md`'s step 1: the changelog's 0.1.0 date,
        `YYYY-MM-DD` until then (decided 2026-11-22).
      - **Decided (2026-11-22):** the release workflow will be
        `.github/workflows/release-plz.yml`.
        - **Why now:** crates.io's trusted publishing needs that name, and the workflow comes
          after the first publish.
        - **The effect:** trusted publishing can be configured, and the token revoked, right
          after the publish, before the workflow file exists. That assumes crates.io saves a
          configuration for a file that doesn't exist yet, which its RFC suggests but doesn't
          confirm. If it refuses, `Releasing.md`'s step 7 configures it after the `release-plz`
          PR instead.
- [x] A crates.io account through GitHub, and an API token scoped to publishing new crates,
      with an expiry. The first publish of a new crate can't use trusted publishing.
- [x] Publish 0.1.0 with `cargo publish --workspace`, in dependency order: `ybus_sparse`,
      `ybus_ipm`, `ybus_cuda`, `ybus_powerflow`. Tag the release and make a GitHub release
      from the changelog.
- [x] Trusted publishing for each crate on crates.io, linked to the repository's release
      workflow, `release-plz.yml`, so later releases need no stored token. Then revoke the first
      token.
      - **Done by the maintainer** (2026-11-22): the account, the publish of 0.1.0, the
        `v0.1.0` tag and GitHub release, and trusted publishing on each crate.
- [x] Check what was published:
      - docs.rs built each crate, with the feature labels
      - each crates.io page shows its README with working links
      - a new project that depends on `ybus_powerflow` with `features = ["rayon", "cuda"]`
        builds

      Then the root README's crate table gets crates.io and docs.rs links.
      - **Checked (2026-11-22):**
        - **docs.rs** reports all four 0.1.0 builds successful. `DcStudy`'s page shows the
          `cuda` and `rayon` labels.
        - **The READMEs on crates.io** have no relative links (15–17 links each, all absolute).
        - **A new project** depending on `ybus_powerflow` 0.1.0 with `rayon` and `cuda`
          resolved it from crates.io and built, with no CUDA toolkit needed.
        - **The README's crate table** links each crate's crates.io and docs.rs pages.
- [x] `release-plz`, for every release after 0.1.0. Configured (2026-11-22):
      `release-plz.toml` and the workflow, and `Releasing.md`'s routine. Decided:
      - **Testing:** the first release PR tests it, since nothing publishes until it merges.
        A local `release-plz update` run was blocked by the agent's permissions.
      - **The token:** a GitHub App's, so CI runs on the release PR.
      - **The changelog:** one generated section per release, rewritten in the PR.

      Left: the maintainer makes and installs the App (`Releasing.md`, "Once: the GitHub
      App"), and the first release PR confirms the configuration. The item is checked then.
      **Confirmed (checked 2026-12-24):** the release PRs for 0.2.0 to 0.4.2 (#102 to #118)
      ran CI and published, tagged and made the GitHub releases on merge. `Releasing.md`
      records what they showed about versions, the changelog and the tokens.
      - **Its configuration:** `release-plz.toml`, with the four crates in one version group and
        the changelog's layout.
      - **A workflow with its two jobs,** in `.github/workflows/release-plz.yml`, the name
        trusted publishing was configured with:
        - `release-pr` opens and updates the release PR.
        - `release` publishes, tags and makes the GitHub release when that PR merges, through
          trusted publishing.
      - **Its `cargo-semver-checks` run** is P4's required check before each release.
      - **The repository setting** that lets GitHub Actions open PRs.

      `docs/Releasing.md` gains the routine: review the release PR, correct its version for
      behaviour breaks the check can't see, edit its changelog, and merge. The first release
      it runs is the test of the setup.

## Phase P6: Later

- **The C library:** built libraries and the header as GitHub release assets, when the ABI
  policy reaches 1.0. `cargo-c` is one way to build them with a pkg-config file.
- **Python wheels** on PyPI, after FFI phase F7's bindings.
- **A `ybus` crate** that re-exports the family, if one name to depend on proves useful.
- **1.0:** what each crate needs before its API is promised stable.

## Release tooling

What each tool automates, as of 2026-11. The project's PRs are the unit of review, and its
commit messages are plain sentences, not Conventional Commits.

| | Plain Cargo | `cargo-release` | `release-plz` | `cargo-smart-release` | `release-please` |
|---|---|---|---|---|---|
| Runs | locally or in CI | locally | in CI (GitHub Action) | locally | in CI (GitHub Action) |
| Version bumps | by hand | one command, updating dependents' requirements | proposed in a release PR, editable before merging | from commits | proposed in a release PR |
| Changelog | by hand | by hand, with search-and-replace of the "Unreleased" heading | generated from commits, in the release PR | generated from commits | generated from commits |
| Semver checks | run separately | as a hook | built in: a detected break raises the bump | none | none |
| Publish order | `--workspace` orders it | orders it | orders it | orders it | doesn't publish; needs a separate step |
| Tags and GitHub releases | by hand | tags | both | both | both |
| Trusted publishing | through `crates-io-auth-action` | no; uses a local token | built in | no | through the separate step |
| Needs Conventional Commits | no | no | for `feat`/`fix` bumps; others are patch bumps | yes | yes |

**What this project's choice turns on:**
- **The release PR model matches the workflow.** `release-plz` puts every release through a PR
  with its version bumps and changelog, reviewed like any change, and publishes when it merges.
- **Conventional Commits barely matter at 0.x.** `release-plz` bumps the patch for a commit it
  can't classify. A break it detects bumps the minor, and a behaviour break the check misses
  can be fixed by editing the PR. So the project keeps its commit style. The changelog lists
  commit subjects; this project's are full sentences, which read well, and can be edited too.
- **`cargo-release` keeps the token on the maintainer's machine**, and its changelog is written
  by hand. That suits rare releases, but each still needs `cargo-semver-checks` run as a hook.
- **Plain Cargo needs no new tool:** `cargo publish --workspace`, `cargo semver-checks`, a
  hand-kept changelog, and `docs/Releasing.md` listing the steps. It's the fallback for any of
  the others, and the way the first publish goes regardless.
- **`cargo-smart-release` and `release-please`** fit worse. The first isn't meant for CI; the
  second needs Conventional Commits and doesn't publish to crates.io itself.

**Decided (2026-11-11), as recommended:**
- **The tool:** `release-plz` from the second release. The first publish uses plain Cargo, since
  trusted publishing can't create a crate. The maintainer works through that first by hand.
- **One shared version for the four crates**, `version.workspace = true`. `ybus_powerflow`
  re-exports `ybus_ipm`'s types, and both use `ybus_sparse`'s, so their breaks travel
  together anyway, as with `bevy`'s and `polars`' crates. One version is simpler
  to read than four. `release-plz` and `cargo-release` both support that.
