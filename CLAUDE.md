# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What This Is

Riker is a fast Rust CLI toolkit that ports key QC metrics tools from Picard/fgbio. It processes SAM, BAM, and CRAM files and produces sequencing QC metrics in TSV format — with lowercase headers, no metadata lines, and `frac_` instead of `pct_` naming conventions.

## Commands

```bash
# Build
cargo build
cargo build --release

# Test (uses nextest)
cargo ci-test                          # all tests
cargo nextest run <test_name>          # single test by name
cargo nextest run --test test_isize    # all tests in one integration test file

# Lint and format
cargo ci-lint                          # clippy with pedantic warnings as errors
cargo ci-fmt                           # check formatting (--check mode)
cargo fmt --package riker-ngs          # apply formatting
```

The `ci-*` aliases are defined in `.cargo/config.toml`. CI runs all three.

## Release Packaging

`cargo build --release` and `cargo install riker-ngs` produce **portable**
binaries (no `target-cpu=native`) so users on any reasonable hardware get a
working binary. Distribution channels do the per-platform tuning:

- **x86_64 release / bioconda**: `cargo multivers --profile dist` produces
  a single launcher embedding three CPU variants (`x86-64`, `x86-64-v2`,
  `x86-64-v4`) and dispatches to the highest match at startup. Configured
  via `[package.metadata.multivers.x86_64]` in `Cargo.toml`. The launcher
  is tiny and the embedded variants are delta-compressed.
- **aarch64 release / bioconda**: `cargo build --profile dist`. A single
  portable ARMv8-A binary; `target-cpu=native` showed no measurable win on
  Graviton 4 vs generic, so multivers isn't worth the variant infra.
  Note: do not run `cargo multivers` on aarch64 -- the v1/v2/v3/v4 default
  list is x86_64-only; on aarch64 it would attempt one build per CPU rustc
  knows about (76+), which is slow and pointless given the ~0% gain.
- **`[profile.dist]`** inherits `release` with `incremental = false` for
  deterministic multivers delta-compression. Profiles can't carry
  rustflags on stable Rust, so per-variant `-C target-cpu=...` is supplied
  by `cargo multivers` itself.

For local benchmarking on the host's full ISA (no distribution concerns):

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

This is opt-in to keep `cargo install` sensible for users on older silicon.

## Architecture

### Crate Structure

- `riker` — binary + library (`riker_lib`)
- `riker_derive` — proc-macro crate for `#[derive(MetricDocs)]` and `#[multi_options]`

The library is named `riker_lib` (see `[lib]` in `Cargo.toml`). External code and tests reference it as `riker_lib::...`.

### Command Pattern

Each subcommand is a struct implementing the `Command` trait (`src/commands/command.rs`). The `Subcommand` enum in `main.rs` dispatches to them via a `match` in `impl Command for Subcommand`.

To add a new command:
1. Create `src/commands/<name>.rs` with the command struct + options struct + collector + metric structs
2. Add `pub mod <name>;` to `src/commands/mod.rs`
3. Add a variant to `Subcommand` in `src/main.rs` and a match arm in `Command::execute()`
4. Integrate with the `multi` command (add `CollectorKind` variant, flatten `MultiMyOptions`, add `build_collectors` arm)
5. Register metric structs in `src/commands/docs.rs`

See the "Adding a New Command" section in `CONTRIBUTING.md` for the full walkthrough.

### Command Module Ordering

Command modules must follow this ordering convention:

1. **`use` statements**
2. **Constants and type aliases**
3. **Structs/enums, each immediately followed by all its impl blocks:**
   - Options struct (e.g. `ErrorOptions`) + `impl` + `impl Default`
   - Command struct (e.g. `Error`) + `impl` + `impl Command`
   - Collector struct (e.g. `ErrorCollector`) + `impl` + `impl Collector`
   - Metric structs (output row types)
   - Helper structs/enums — ordered higher-to-lower level (if A uses B, A comes first), then by importance to the overall implementation
4. **Module-level functions** (functions operating on primitives or external types)
5. **`#[cfg(test)] mod tests`**

**Impl block rules:**
- Consolidate all inherent methods into one `impl` block per struct; keep each trait impl as a separate block
- Trait impls go immediately after the struct's own `impl` block
- Within an impl block, order methods callers-before-callees (higher in the call stack first); constructors (`new`) always come first
- Functions that naturally belong to a type we own should be methods, not standalone functions

### Collector Pattern

Each command's core logic lives in a `Collector` struct implementing the `Collector` trait (`src/collector.rs`):

```rust
pub trait Collector: Send {
    fn initialize(&mut self, header: &Header) -> Result<()>;
    fn accept(&mut self, record: &RikerRecord, header: &Header) -> Result<()>;
    // Default loops over `accept`; override to amortize per-batch setup.
    fn accept_multiple(&mut self, records: &[RikerRecord], header: &Header) -> Result<()>;
    fn finish(&mut self) -> Result<()>;
    fn name(&self) -> &'static str;
    // Which expensive RikerRecord fields this collector reads (drives decode).
    fn field_needs(&self) -> RikerRecordRequirements;
    // Relative per-record cost; `multi` balances workers by this (default 1).
    fn cost_hint(&self) -> u32 { 1 }
}
```

Collectors store all configuration (output paths, reference handle, thresholds) as fields set at construction. The trait methods only receive the header and records. This design enables the `multi` command to feed a single input pass to multiple collectors in parallel.

### Metrics Serialization

- All serialization utilities live in `src/metrics.rs`
- Per-tool metric structs live in their command file (e.g., `InsertSizeMetric` in `src/commands/isize.rs`)
- Float serializers: `serialize_f64_2dp`, `serialize_f64_5dp`, `serialize_f64_6dp`, `serialize_opt_f64_5dp`
- `write_tsv<T: Serialize>(path, rows)` writes tab-separated output with no metadata lines
- The `#[derive(MetricDocs)]` macro (from `riker_derive`) extracts doc comments from metric structs at compile time for the `riker docs` subcommand
- The `#[multi_options("prefix", "Heading")]` macro (from `riker_derive`) generates prefixed `Multi<Name>` companion structs for per-tool options in the `multi` command, with `validate()` for required-field checking

### Shared CLI Option Groups

Reusable `#[derive(clap::Args)]` structs in `src/commands/common.rs`:
- `InputOptions` — `--input`
- `OutputOptions` — `--output`
- `ReferenceOptions` — `--reference` (required FASTA with .fai)
- `OptionalReferenceOptions` — `--reference` (optional FASTA with .fai)

Interval and duplicate-handling flags (`--intervals`, `--include-duplicates`,
etc.) are declared per-command, not shared.

### Key Source Modules

| Module | Purpose |
|--------|---------|
| `src/sam/alignment_reader.rs` | `AlignmentReader` — sequential reads (BAM via noodles, CRAM via rust-htslib); `set_requirements()` (required before reading) fixes the fields to decode (on CRAM, htslib skips the rest), then `fill_record()` reads in place, `riker_records()` iterates. `IndexedAlignmentReader` — region queries on indexed BAM/CRAM, both via rust-htslib |
| `src/sam/record_filter.rs` | Filtering predicates (secondary, duplicate, PF, MAPQ) |
| `src/sam/pair_orientation.rs` | `PairOrientation` enum (FR/RF/Tandem) |
| `src/fasta.rs` | FASTA loading via noodles `IndexedReader`, wrapped in `Fasta` |
| `src/vcf.rs` | Indexed VCF/BCF reading, variant mask pre-loading |
| `src/intervals.rs` | Auto-detect IntervalList vs BED, parse to 0-based half-open |
| `src/progress.rs` | Progress logger (logs every N records) |
| `src/plotting.rs` | Plotting utilities and color palette |

### Error Command Architecture

The `error` command (`src/commands/error.rs`) has a unique dual execution path:

- **Standalone** (`riker error`): Uses `IndexedAlignmentReader` for per-region queries. Faster for solo runs.
- **Multi** (`riker multi --tools error`): Implements the `Collector` trait, receiving records sequentially.

Both check reads against a full-contig `RegionContext`, with the positions outside the intervals masked.

Performance-critical design choices (benchmarked):
- `CovariateValue` enum is deliberately 8 bytes — do not add larger variants without benchmarking
- Uses `rustc-hash` (fxhash) for HashMap keys — benchmarked 2.8× faster than std SipHash for covariate key types
- `StringInterner` avoids per-base string allocation for covariate values
- `BaseCovariateCache` computes each stratifier value at most once per base
- VCF variant masks are pre-loaded at initialization (not stored as `IndexedVcf` on the collector) to avoid `unsafe impl Send`

## Testing Conventions

- **No checked-in test data** — all BAM/FASTA/interval/VCF data is built programmatically
- Integration tests live in `tests/test_<command>.rs`; unit tests are inline `#[cfg(test)]` modules
- Shared fluent builders live in `src/test_support/` behind the `test-support` feature (also compiled under `cfg(test)` for the lib's own unit tests), so `tests/` and inline unit tests use one vocabulary. Import as `riker_lib::test_support::*` (integration) or `crate::test_support::*` (inline):
  - `read()` / `pair()` — build a `RecordBuf` / FR pair; bases derive from a frozen reference, so `.sub(off, base)` plants a mismatch, `.matching_ref(&fasta)` uses a custom one
  - `SamBuilder` / `coord_builder()` — collect records and write a temp BAM/SAM/CRAM (`to_temp_bam()` / `to_temp_indexed_bam()` with a BAI index); resolves contig names against its own header
  - `FastaBuilder` — temp FASTA + `.fai` (frozen hg38-mini default, or custom contigs); `BedBuilder` / `VcfBuilder` — temp BED / bgzip+tabix VCF
  - `drive_collector(collector, bam)` — run a `Collector` over a BAM; `cigar::parse("10S80M10S")`
  - `crate::assert_close!(a, b[, eps])` — inclusive float comparison (`|a - b| <= eps`)
- `tests/helpers/mod.rs` keeps only `read_metrics_tsv::<T>(path)` for deserializing TSV output

## Output Format Conventions

- TSV files: lowercase snake_case headers, tab-separated, no metadata/comment lines
- Fractions use `frac_` prefix (not `pct_`)
- PF-filtered reads don't use `pf_` field prefix
- No per-RG/library/sample breakdown (all reads in file combined)

## Code Safety

- `#![deny(unsafe_code)]` is enforced in both `src/lib.rs` and `src/main.rs` — avoid `unsafe` and find safe alternatives (e.g. pre-loading data rather than storing non-`Send` types on collectors)
