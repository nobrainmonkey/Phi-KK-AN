# Plan: TOF kaon tree for the PID efficiency

For the data-driven PID efficiency. One maker, one pass over the Run-19 Au+Au MuDst (SL23e),
peripheral hadronic events.

| tree | status | content |
|---|---|---|
| `KaonTree` | **to do**: extend the existing tree | single TOF-identified kaons |
| `tp_uls`, `tp_ls` (hadronic φ tag and probe) | **deferred**, see the last section | φ pairs with a TOF-kaon tag and an untagged probe |

The kaon tree is the nσ "pool" (the donor of the dE/dx response) and the nσ_K calibration
sample. It exists already; it gets four new dE/dx branches and a wider centrality.

Every accessor below was checked in `~/star-sw/StRoot` (SL23e): `StMuDSTMaker/COMMON`,
`StEvent`, `StRefMultCorr`. I do not have the current maker code, so the existing selection is
taken from `data/README.md` and from the branches of `data/kaon_mudst.root`.

## 1. Event selection

| cut | value | MuDst call |
|---|---|---|
| Trigger | 700001 | `muEvent->triggerIdCollection().nominal().isTrigger(700001)` |
| Bad runs | `StRefMultCorr` list and the six runs of the analysis | `refmultCorr->isBadRun(run)` |
| Vertex | highest-ranked vertex, index 0 | `StMuDst::setVertexIndex(0)` before reading tracks |
| V_z | \|V_z\| < 50 cm | `muEvent->primaryVertexPosition().z()` |
| V_r | < 2 cm | `sqrt(x² + y²)` of the same position |
| Centrality | **60–80%** (was 70–80%) | `getCentralityBin9()` equal to 0 (70–80%) or 1 (60–70%) |

The six analysis bad runs: 20193002, 20193005, 20193007, 20193016, 20193017, 20190042.

Centrality setup, per event:

```cpp
StRefMultCorr *refmultCorr = CentralityMaker::instance()->getRefMultCorr();
refmultCorr->init(run);
refmultCorr->initEvent(muEvent->refMult(), vz, muEvent->runInfo().zdcCoincidenceRate());
int cent9 = refmultCorr->getCentralityBin9();
```

## 2. Track quantities and how to read them

`track` is a `StMuTrack*` from `StMuDst::primaryTracks(i)` after `setVertexIndex(0)`.

| quantity | MuDst call | note |
|---|---|---|
| pT, η, φ | `track->pt()`, `eta()`, `phi()` | primary track, at the vertex |
| momentum | `track->p().mag()` | same as pT·cosh(η); this is the p used for PID matching in the φ analysis |
| charge | `track->charge()` | |
| hits | `track->nHits()` | the hit count of the analysis cut (≥ 20) |
| fit hits | `track->nHitsFit()` | includes the vertex point; `nHits` = `nHitsFit` − 1 for primaries in the φ tuple |
| possible hits | `track->nHitsPoss()` | |
| **dE/dx hits** | `track->nHitsDedx()` | new |
| **dE/dx** | `track->dEdx()` | new. Truncated mean (I70), GeV/cm |
| **dE/dx error** | `track->probPidTraits().dEdxErrorTruncated()` | new. Relative resolution: nσ = ln(measured/expected)/error |
| **dE/dx track length** | `track->probPidTraits().dEdxTrackLength()` | new. cm |
| nσ | `track->nSigmaKaon()`, `nSigmaPion()`, `nSigmaElectron()`, `nSigmaProton()` | the stored values, as in the φ tuple |
| DCA | `track->dcaGlobal().mag()` | use whichever of `dca()` / `dcaGlobal()` the current maker uses |
| TOF match | `track->btofPidTraits().matchFlag()` | > 0 is a match |
| β | `track->btofPidTraits().beta()` | |
| TOF path, time | `track->btofPidTraits().pathLength()`, `timeOfFlight()` | already stored |
| m² | p²·(1/β² − 1) | with p = `track->p().mag()` |

## 3. Kaon tree (`KaonTree`)

Keep the tree as it is (one entry per event with at least one kaon, track branches are
vectors). Changes:

| change | from | to |
|---|---|---|
| Centrality | 70–80% | 60–80% |
| New branch `track_nHitsDedx` | — | `vector<UShort_t>` |
| New branch `track_dEdx` | — | `vector<Float_t>` |
| New branch `track_dEdxError` | — | `vector<Float_t>` |
| New branch `track_dEdxLength` | — | `vector<Float_t>` |

Track selection, unchanged:

- primary track of vertex 0, `nHits >= 20`, `nHits/nHitsPoss > 0.52`;
- TOF matched, 0 < β < 1;
- **0.22 < m² < 0.28 GeV²/c⁴.** The file in use has 0.22; `data/README.md` says the current
  code has 0.23. Use 0.22, since `tof_pool.C` selects 0.22–0.28.
- **No cut on any nσ.** The pool must be unbiased in dE/dx.

Existing branches to keep, names and types unchanged:

- track: `track_pt`, `track_eta`, `track_phi`, `track_charge`, `track_nHits`, `track_nHitsFit`,
  `track_nHitsPoss`, `track_dca`, `track_nSigmaPion`, `track_nSigmaKaon`, `track_nSigmaProton`,
  `track_nSigmaElectron`, `track_tof_beta`, `track_tof_pathLength`, `track_tof_time`,
  `track_tof_matchFlag`, `track_m2`;
- event: `event_vx`, `event_vy`, `event_vz`, `event_vr`, `event_nPrimaryTracks`,
  `event_nVertices`, `event_runNumber`, `event_eventId`, `event_refMult`, `event_refMultCorr`,
  `event_weight`, `event_cent9`, `event_cent16`, `event_bbc_east`, `event_bbc_west`,
  `event_zdcCoincRate`, `event_triggerIds`.

## 4. Loop, in order

```cpp
// event
if (!muEvent->triggerIdCollection().nominal().isTrigger(700001)) return kStOK;
if (refmultCorr->isBadRun(run) || isAnalysisBadRun(run)) return kStOK;
StMuDst::setVertexIndex(0);
StThreeVectorF vertex = muEvent->primaryVertexPosition();
if (fabs(vertex.z()) >= 50 || vertex.perp() >= 2) return kStOK;
refmultCorr->init(run);
refmultCorr->initEvent(muEvent->refMult(), vertex.z(), muEvent->runInfo().zdcCoincidenceRate());
int cent9 = refmultCorr->getCentralityBin9();
if (cent9 != 0 && cent9 != 1) return kStOK;          // 70-80% and 60-70%

// tracks
for (each primary track) {
    if (track->nHits() < 20) continue;
    if (track->nHits() <= 0.52 * track->nHitsPoss()) continue;
    if (track->btofPidTraits().matchFlag() == 0) continue;
    float beta = track->btofPidTraits().beta();
    if (beta <= 0 || beta >= 1) continue;
    double p = track->p().mag();
    double m2 = p * p * (1 / (beta * beta) - 1);
    if (m2 <= 0.22 || m2 >= 0.28) continue;
    push the track into the KaonTree vectors, including the four new dE/dx branches;
}
if (at least one kaon) KaonTree->Fill();
```

## 5. Before the full production

Run a few files and check:

1. With centrality bin 0 only, `KaonTree` reproduces the current file: same m² window, same
   number of kaons per event.
2. `track_pt·cosh(track_eta)` equals `p().mag()`.
3. The stored `track_nSigmaKaon` against ln(`track_dEdx` / expected) / `track_dEdxError`: this
   confirms the new dE/dx branches are the ones behind nσ.
4. Tree size per event, to scale to the full sample.

## 6. What the tree is used for afterwards

- nσ_K shift against momentum, as now.
- The donor pool for the incoherent PID efficiency: matched in charge and momentum, and in
  `nHitsDedx` if the response turns out to depend on it.
- Diagnostics first: nσ_K mean and width, and nσ_π, against `nHitsDedx` and η inside the pool.

Not planned: TOF local y and z, a wider m² range, hits in the inner sectors.

---

## Deferred: hadronic φ tag-and-probe trees (`tp_uls`, `tp_ls`)

**Not part of the production now.** Decided 2026-11-25.

Why it is deferred:

- What we need from it is the tail of the kaon nσ response. In hadronic events every tag pairs
  with all other tracks of the vertex, and the fluctuation of the background subtraction lands
  on that same tail.
- Requiring exactly two tracks at the vertex does not give a clean hadronic sample: it selects
  UPC-like events, which is the existing `data/phi-kk-mudst.root`. In two-track events the TOF
  m² has no pion or kaon peak (no good start time), so the TOF cannot be the tag there.
- It would only fill the two gaps of the TOF pool (|η| > 0.9, p < 0.16 GeV/c). The coherent
  sample does not need it, and for the incoherent sample the UPC data cross-checks cover the
  same region: the sideband-subtracted χ²_KK fit, the χ²_ππ count, and the φ tag and probe on
  the existing file.
- The PID correction is a few percent, against statistical errors of 7% and 16%.

Come back to it if:

- the pool response changes clearly with η inside 0–0.9, so that extrapolating to 1.5 is a
  guess; or
- the pool prediction and the UPC data cross-checks disagree by more than their errors.

The design, kept for that case. It runs in the same event loop as the kaon tree, with the same
event selection, and the tag is exactly a kaon of the kaon tree.

| object | selection |
|---|---|
| Tag | a `KaonTree` kaon (section 3) |
| Probe | any other primary track of vertex 0 with `nHits >= 20` and pT < 1 GeV/c. No dE/dx cut, no TOF requirement |
| Pair | invariant mass < 1.1 GeV/c², kaon mass for both tracks, from the primary momenta |

- Two flat trees, one entry per ordered tag–probe pair: `tp_uls` (opposite charge), `tp_ls`
  (same charge). A pair of two TOF kaons is written twice, once with each as the tag.
- Branches: `mass`, `pair_pt`, `pair_y`; the event branches;
  `probe_` pt, eta, phi, charge, nHits, nHitsFit, nHitsPoss, nHitsDedx, dEdx, dEdxError,
  dEdxLength, the four nσ, dca, tof_matchFlag, tof_beta, m2 (−999 if not matched);
  `tag_` pt, eta, phi, charge, nHits, nHitsDedx, nSigmaKaon, m2.
- Analysis: probe response in a tight mass window (about 1.012–1.028) minus the sideband
  (about 1.04–1.08) or the like-sign pairs, in bins of probe momentum and η. Never cut on the
  probe's dE/dx.
- Open risk: at low track multiplicity the TOF start time may be poor, as in the two-track
  events; check the m² peaks against multiplicity before relying on a low-multiplicity selection.
