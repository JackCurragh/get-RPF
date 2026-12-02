# getRPF 0.6.1 release preparation

This release expands source-backed protocol handling, repairs insert inference,
and integrates conservative per-original-read-length preparation and bounded
alignment fallback. Unresolved ends retain candidate biological sequence.

Local validation on 2 December 2026: 224 source tests passed (32 skipped),
22 real-panel/held-out extraction tests passed (one existing expected failure),
40 pipeline tests passed, and lint/type/package checks passed. Both million-read
preparation runs reconcile emitted and rejected counts. The Diagenode restricted
barcode variant is supported by EP3798319A1 and corroborated position by position.

Release gates run on GitHub's Linux runner. CI now builds the candidate image
and executes the exact-insert/final-placement STAR canary. The release verifies
main ancestry and version consistency, reuses the gated distributions, tests
its actual image before pushing versioned tags, and smoke-tests the published
digest. Local macOS STAR emulation is not used as release evidence.

The version tag must not be pushed until integration CI passes. Deployment pins
in the downstream pipeline remain unchanged. Full downstream RiboMetric image
integration is separate from this package release.

The implementation handoff records pre-release diagnostics and local validation;
GitHub Actions and the published package/image are authoritative release state.
