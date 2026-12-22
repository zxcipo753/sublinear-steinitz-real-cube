# Lean 4 Quadruple-Kernel Formal Verification

This archive accompanies the manuscript *"A sublinear Steinitz bound for the real cube"* (Qian Peng and Peiwei Wu) and provides a complete, self-contained Lean 4 formalization of Sections 1–6.

## Verified Scope

The formalization covers all main theorems, lemmas, corollaries, and examples of Sections 1–6, excluding only the optional second proof of the scheduling lemma in Appendix A:

- **Theorem 1** (`SublinearSteinitz.thm_main`, `steinitzConst_le`, `thm_steinitz_two_sided`, `steinitzConst_le_signedSeriesConst`)
- **Theorem (I)** (`SublinearSteinitz.thm_interval`)
- **Section 2.1** (`sign_split_bound`, `chobanyan_transference`, `floating_variables_signing`, `elementary_reordering_bound`)
- **Lemma 2** (`lem_finite_signing`, `lem_finite_reordering`) — proved from scratch via the continuous hyperbolic-cosine Metropolis chain and three-way coupling, not axiomatized
- **Lemmas 3–5** (`lem_survival`, `lem_crossing`, `lem_smooth_grad`, `lem_smooth_lip`, `lem_smooth_taylor`)
- **Lemma 6 & Example** (`lem_schedule`, `example_vertex_quotas`)
- **Lemma 7 & Section 5.2** (`lem_packets`, `sparse_nonneg_decomp`)
- **Section 6.1 & Corollaries 8–9** (`thm_lower_bound`, `thm_signed_vs_unsigned_gap`, `cor_pairs`, `cor_weighted`)

## Verification Metrics

| Check | Result |
| --- | --- |
| Toolchain | Lean `4.35.0` (`eb6cafb7290e8bd5f2937522d8d804f58f02bafc`), Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679` |
| Source footprint | `12,332` lines across `13` `.lean` files (`11` library modules + `Audit.lean` + root `SublinearSteinitz.lean`) |
| Exported targets | `79` declarations (`24` headline results, `24` Spec-Gate headline bindings, `3` positivity/norm gates, `4` explicit `rfl` type-equality gates, `24` native `rfl` primitive unfolding gates) |
| Forbidden tokens | `0` code hits (`sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `partial`, `opaque`, `set_option linter.* false`) |
| Axiom audit (`Audit.lean`) | `79/79` declarations strictly within `[propext, Classical.choice, Quot.sound]` |
| Kernel 1 (`lake --wfail build`) | `EXIT 0` (`2,872` jobs, `0` errors, `0` warnings) |
| Kernel 2 (`leanchecker --verbose --from-export`) | `EXIT 0` (accepted exported proof term) |
| Kernel 3 (`leanchecker-paranoid --verbose --from-export`) | `EXIT 0` (accepted exported proof term in paranoid mode) |
| Kernel 4 (Rust `nanoda_bin 0.4.19`) | `EXIT 0` (`47,182` declarations checked with `0` typechecker errors) |

## Archive Integrity

- File: `SublinearSteinitzLean_4K_verified.tar.gz` (`143,814` bytes)
- SHA-256: `99b1b6933728aed67fb564376aee31eab5910249d5724a9324594657e4f6f4a7`
- Exported NDJSON proof term SHA-256 (recorded in `verification_logs/export_ndjson_sha256.txt`): `f7705f9a4985723451c2f79ed6112d51ad01215abe2a80e60976b7e54a4b18b0`

Full logs from all four kernel runs, the axiom audit, the forbidden-token scan, the target list, and per-file SHA-256 checksums are bundled under `verification_logs/` inside `SublinearSteinitzLean_4K_verified.tar.gz`.

## Reproduce Locally

```sh
mkdir -p sublinear-steinitz-lean && tar -xzf SublinearSteinitzLean_4K_verified.tar.gz -C sublinear-steinitz-lean
cd sublinear-steinitz-lean
lake --wfail build
lake env lean SublinearSteinitz/Audit.lean
```
