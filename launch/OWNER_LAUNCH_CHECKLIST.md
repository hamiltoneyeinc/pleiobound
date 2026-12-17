# Owner Launch Checklist — PleioBound (v1.0.0)

**Status:** Locally staged and verified. Zero external pushes, deposits, emails, or social posts have been executed (Human Gate #1).

## Pre-Release Verification (Completed Locally)
- [x] Lean 4.33.1 build clean (`0` errors, `0` warnings, `0` `sorry`, 29 theorems)
- [x] `CheckAxioms.lean` verified standard axioms only (`[propext, Classical.choice, Quot.sound]`)
- [x] `leanchecker PleioBound` exit code `0` (`receipts/leanchecker_status.txt`)
- [x] Independent second-implementation verifier passed (`299` checks across all 30 GWAS pairs + MC, `0` discrepancies, `receipts/verifier_log.txt`)
- [x] Typst manuscript compiled (`paper/pleiobound_paper.pdf`, 7 pages, visually inspected at 100% zoom)
- [x] Visual proof card generated and visually verified (`figures/visual_proof_card.png`, `1280x720`)
- [x] `SHA256SUMS` generated and verified via `bash launch/launch_pleiobound.sh --verify`
- [x] Release gates passed (`paper-style`, `monetization-gate`, `launch-pack-gate`)

## Owner Execution Steps (Only After Explicit Approval)
1. **GitHub Public Repo:** Create `hamiltoneyeinc/pleiobound` (MIT), push local commit + tag `v1.0.0`.
2. **Zenodo Deposit:** Upload `paper/pleiobound_paper.pdf`, code archive, and `zenodo.json` to mint DOI; backfill DOI into `README.md`, `CITATION.cff`, and launch drafts.
3. **Journal Submission:** Submit `paper/pleiobound_paper.pdf` + `launch/JOURNAL_COVER_LETTER.md` to target journal (*Nature Genetics*, *AJHG*, *Biometrika*, or *International Journal of Epidemiology*); pause before final Submit click if agent-assisted.
4. **Identity & Social Launch:** Complete `/root/publication-kits/20261215-breakthroughs/shared/x_rebrand_packet.md` if not yet done; post `launch/draft_x_thread.md` (with `figures/visual_proof_card.png`), `launch/draft_show_hn.md`, and `launch/draft_domain_community.md` during `09:00–11:00 ET`.
5. **Personal Site Update:** Publish `site-update-pleiobound/post.md` once DOI and GitHub URL are live.
