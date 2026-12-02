# Incoherent BBC veto study

The analysis rejects an event when BBC East **or** BBC West fired ("either-side veto") and
corrects with ε_BBC = 0.826 from coherent ρ⁰. This study asks whether that holds for the
incoherent sample (0.3 < pT < 0.9 GeV/c), and compares it with a veto that rejects only events
with **both** sides fired ("both-sides veto").

The macros here change nothing in `results/`. Following this study, the incoherent chain in
`results/incoherent` was switched to the both-sides veto on 2026-12-01 (nominal 0.263 ± 0.017 mb;
before 0.210 ± 0.016 mb). The coherent chain keeps the either-side veto.

## How to run

From this folder, in this order (each takes under a minute):

```bash
root -l -b -q bbc_rho.C
root -l -b -q bbc_rho_fit.C
root -l -b -q bbc_phi.C
root -l -b -q bbc_rho_background.C
```

| macro | sample | what it does | output |
|---|---|---|---|
| `bbc_rho.C` | ρ⁰ → ππ (MuDst tuple) | BBC pattern against pair pT, ZDC rate and ZDC class; are the two sides independent | `output_rho/` |
| `bbc_rho_fit.C` | ρ⁰ → ππ (UPCDst tuple) | veto efficiency with the Söding-fit method of `plots/events/BBC_veto.C`, for both vetoes | `output_rho_fit/` |
| `bbc_phi.C` | φ → KK | signal for the three vetoes, pass fractions, and the test of the ρ⁰ efficiencies | `output_phi/` |
| `bbc_rho_background.C` | ρ⁰ → ππ (MuDst tuple) | what the remnant background under incoherent ρ⁰ is: like-sign pairs, mass shape, extra cuts | `output_rho_background/` |

Each output folder has one text file with every number and the plots.

## Results

**Signal lost to the veto** (fraction passing):

| | either-side veto | both-sides veto |
|---|---|---|
| coherent ρ⁰, fit | 0.826 ± 0.004 | |
| coherent φ | 0.85 ± 0.06 | 1.00 (no pair with both sides fired) |
| incoherent ρ⁰, fit | 0.653 ± 0.032 | 0.955 ± 0.018 |
| incoherent ρ⁰, count | 0.614 ± 0.005 | 0.960 ± 0.002 |
| incoherent φ | 0.669 ± 0.027 | 0.971 ± 0.011 |

- The either-side loss grows with pair pT: in ρ⁰ from 17% below 0.1 to 48% at 0.9 GeV/c
  (`output_rho/rho_veto_vs_pt`). The both-sides loss stays between 1% and 5%.
- The ρ⁰ count is below the fit in the incoherent region because the remnant ππ background is
  large there and the veto removes it preferentially.

**Corrected incoherent φ yield** (all seven pT bins):

| treatment | yield |
|---|---|
| either-side veto, ε = 0.826 (coherent ρ⁰), the analysis now | 261 |
| either-side veto, ε = 0.653 (incoherent ρ⁰) | 331 ± 23 (stat) ± 16 (eff) |
| both-sides veto, ε = 0.955 (incoherent ρ⁰) | 328 ± 19 (stat) ± 6 (eff) |
| no veto | 322 ± 18 (stat) |

The last three agree. The current treatment is about 20% low for the incoherent sample.

**Why the BBC fires** (`output_rho/rho_bbc_vs_zdc`, `rho_veto_vs_rate`, `rho_both_vs_product`):

- No dependence on the ZDC coincidence rate, so it is not a random veto from other collisions.
- A BBC side fires when the ZDC of the same side shows many neutrons (incoherent ρ⁰, West: 8%
  for one neutron, 33% for many) and does not depend on the ZDC of the other side.
- The two sides are independent. Both sides fired, incoherent ρ⁰: observed 3.76 ± 0.19%,
  expected from the product of the two sides 3.88%. Coherent: 0.97 ± 0.04% against 0.86%.
  A hadronic collision would fire both sides together and show as an excess; there is none
  beyond 0.1%.

## The background under incoherent ρ⁰

The Söding fits assign 35–39% of the ULS − LS count of incoherent ρ⁰ to the remnant background,
against 5% for coherent ρ⁰. `bbc_rho_background.C` shows what it is: ππ pairs from events with
more charged particles than the two reconstructed tracks. It is not misidentification and not
out-of-time pileup.

- Like-sign pairs, which a pure π⁺π⁻ event cannot give, are 0.3% of the unlike-sign pairs below
  0.05 GeV/c and 22–26% above 0.4 GeV/c (`output_rho_background/rho_background_vs_pt`).
- The ULS − LS spectrum of the incoherent region sits on a plateau below the peak: the count in
  0.50–0.60 GeV/c² is half of the count in 0.70–0.85, against a fifth for coherent
  (`rho_background_mass`).
- If the extra-particle events give ULS : LS = 2 : 1 (four charged pions, two found), a
  background equal to the LS count survives the subtraction: 28% of ULS − LS in the incoherent
  window, the size the fits find.
- Electron or kaon rejection and a tighter pion PID change nothing. Requiring both tracks TOF
  matched, or no TOF hit beyond the two tracks, lowers LS/ULS from 22% to 17%. Only "exactly 2
  global tracks" halves it (11%), and that keeps 7% of the pairs.
- These events fire the BBC more often than the signal: LS pairs pass the either-side veto at
  0.47 (ULS − LS: 0.63) and the both-sides veto at 0.92 (ULS − LS: 0.96).
- They are not nucleus–nucleus (hadronic) collisions, which would fire both BBC sides together.
  For the LS pairs of the incoherent region, both sides fire in 7.9 ± 0.3% of the events, below
  the 9.0% expected from the two sides separately (East 24%, West 37%); 47% fire neither side.
  The activity is one-sided, as for a photon hitting one nucleus and producing several particles.

The φ yield is not exposed to this: the φ peak is narrow, the sideband subtraction removes
continuum, and like-sign pairs in the φ window are 2% of the unlike-sign ones.

## Reading of the result

- Coherent: the either-side veto with ε_BBC = 0.826 is consistent (φ itself gives 0.85 ± 0.06).
- Incoherent: the either-side veto needs its own efficiency (0.65), which has a 5% error and
  cannot be measured per pT bin (the Söding fit is not stable in single bins). The both-sides
  veto keeps the rejection of two-sided events, loses about 4%, and its efficiency is known to
  0.2% from the count.

## Things to know

- The sideband ratio R is 0.1372 with the either-side veto (nominal analysis) and 0.1504
  without a veto (run `no_bbc_veto` of `results/incoherent`). The second value is also used for
  the both-sides veto; it was not refitted for that sample.
- The either-side veto does not remove events with forward particles on one side only when the
  other veto is used. The incoherent yield then includes φ production with nucleon dissociation.
  This study does not separate that from breakup fragments.
- φ by ZDC class (`output_phi/bbc_phi.txt`, part 4) has few pairs per class; the independence
  test rests on ρ⁰.
- The ρ⁰ MuDst tuple holds 0.50 < M_ππ < 1.04 GeV/c², so the background shape outside that range
  is not seen, and which final states it comes from was not identified.
- ZDC classes are cuts on the ADC sum of one side (below 200, 200 to 700, above 700), chosen from
  the single-neutron peak in `output_rho/rho_zdc_adc`. They are used only to show the mechanism.
