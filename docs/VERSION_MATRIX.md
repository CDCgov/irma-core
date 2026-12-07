# IRMA vs. IRMA-core Compatibility Matrix

This matrix can help with tracking which version of IRMA-core shipped with which version of [IRMA]. Using IRMA's pre-packaged [releases](https://github.com/CDCgov/irma/releases) is preferred.

| IRMA version    | IRMA-core version | Notes                                                                                              |
| --------------- | ----------------- | -------------------------------------------------------------------------------------------------- |
| v1.5.0          | 0.12.1            | The `phase` process is now used to calculate and write distance matrices.                          |
| v1.4.0          | 0.11.0            | Deterministic phase numbering; AVX512 multiversioning in Zoe                                       |
| v1.3.4 - v1.3.5 | 0.10.0            | Fix bug with tabs in FASTQ headers                                                                 |
| v1.3.2 - v1.3.3 | 0.9.1             | Integrates a new `phase` process; exposes experimental `aligner` for `ASSEM_PROG`                  |
| v1.3.1          | 0.6.2             | Better errors, zipped reader used in `preprocess`; `sampler` functionality exists but not exposed. |
| v1.3.0          | 0.5.1             | Unified preprocessing + mandatory IRMA-core; `trimmer` functionality exists but not exposed.       |

## Legacy tagging

| IRMA-core compatibility tag | IRMA-core version | Notes                                              |
| --------------------------- | ----------------- | -------------------------------------------------- |
| IRMA@v1.1.5                 | 0.1.4             |                                                    |
| IRMA@v1.1.4                 | 0.1.3             | Fix unstable dependencies for the latest nightly.  |
| IRMA@v1.1.2                 | 0.1.2             | Updated to maintain compatibility with `std::simd` |
| IRMA@v1.1.1                 | 0.1.1             |                                                    |
| IRMA@v1.1.0                 | 0.1.0             | Initial release.                                   |

[IRMA]: https://github.com/CDCgov/irma
