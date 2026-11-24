# Addendum to the frozen confirmation protocol — 2026-11-21

Scope: a factual correction only. This addendum does **not** amend
`CONFIRMATION_PROTOCOL_V1_FROZEN_2026-11-08.md`, and does not alter any file whose
SHA-256 is recorded in `confirmation_v1/freeze.json`. The frozen protocol, the
frozen hashes, the once-only reserved-center execution, and all reported results
remain exactly as executed on 2026-11-08.

## Correction

The frozen protocol's "Known limitations" list states that clinical image
feedback came from a co-author breast surgeon and not from an independent breast
radiologist. The author team confirmed on 2026-11-21 that (i) the co-author has
both breast-surgery and breast-imaging expertise, (ii) the review **was blinded**,
and (iii) it **was not independent**, because the reviewer is a member of the
author team. Other review tasks in the project were conducted independently;
those are not the five-case clinical image review reported in the manuscript.
Accordingly, the manuscript wording states the qualification and the blinded
design accurately, and explicitly declines independence.

The corrected manuscript sentence (main.tex / main_review.tex) reads:

> Blinded clinical image review was provided by a co-author with breast surgery and breast imaging expertise on a small set of cases; the reviewer was not independent of the study team, and the review was used only to motivate the operator analysis.

## Why this does not change the frozen experiment

- The clinical review was never an input to model fitting, calibration,
  threshold selection, center reservation, the primary endpoint, or any
  secondary/tertiary endpoint. The frozen protocol already states that the
  feedback "was used only to motivate the operator analysis".
- No data, code, input table, partition, hash, or result is modified by this
  correction. The registered contrast, p-value and conclusions are unchanged.
- This is a reporting correction about a reviewer's qualification, not a change
  to the study design, analysis set, or interpretation of the confirmatory
  comparison.

## What remains a limitation

The review covered a small, fixed set of cases; it was blinded but not
independent, did not use full bilateral/dynamic examinations for every case, and
did not establish reader agreement. These scope limits remain reported in the
manuscript and are not removed by this addendum.
