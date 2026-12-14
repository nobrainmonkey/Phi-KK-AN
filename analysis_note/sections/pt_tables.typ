// Tables use the same ROOT outputs as results/combined/final_plots.C.
#let load-bins(path, n) = {
  let rows = csv(path, delimiter: "\t", row-type: dictionary)
  assert.eq(rows.len(), n)
  rows
}
#let coh-pt = load-bins("../../results/coherent/output/systematics/pt_summary.tsv", 4)
#let mid-pt = load-bins("../../results/intermediate/output/systematics/pt_summary.tsv", 2)
#let inc-pt = load-bins("../../results/incoherent/output/systematics/pt_summary.tsv", 7)

#let coh-y = load-bins("../../results/coherent/output/systematics/y_summary.tsv", 3)
#let inc-y = load-bins("../../results/incoherent/output/systematics/y_summary.tsv", 5)

#let fixed(x, digits) = {
  let parts = str(calc.round(float(x), digits: digits)).split(".")
  parts.first() + "." + (parts.at(1, default: "") + "0" * digits).slice(0, digits)
}
#let density(row, key, digits) = {
  let value = fixed(row.at("d" + key), digits)
  let stat = fixed(row.at("stat_" + key), digits)
  let up = fixed(row.at("up_" + key), digits)
  let down = fixed(row.at("down_" + key), digits)
  if up == down {
    [$#value plus.minus #stat plus.minus #up$]
  } else {
    [$#value plus.minus #stat thin ""^(+#up)_(-#down)$]
  }
}
#let pt-rows(rows, a, b) = rows.map(r => (
  [#(r.low)--#r.high], density(r, "pt", a), density(r, "pt2", b)
)).flatten()

#let y-interval(r) = [$#float(r.low) "to" #float(r.high)$]
#let y-rows(rows) = rows.map(r => (
  y-interval(r), density(r, "y", 4), []
)).flatten()

#let breakdown(rows, overlap) = rows.map(r => {
  let pct(key) = fixed(r.at(key + "_pct"), 2)
  let edge(key) = int(calc.round(1000 * float(r.at(key))))
  let up = fixed(r.total_up_pct, 1)
  let down = fixed(r.total_down_pct, 1)
  let ov = if overlap == none { [–] } else { pct(overlap + "_overlap_down") }
  (
    if "dy" in r { y-interval(r) } else { [#edge("low")--#edge("high")] },
    pct("nhits_up"), pct("chi2_kk_up"), pct("mass_window_up"),
    pct("signal_shape_up"), pct("fit_range_up"), pct("yield_method_up"),
    pct("correction_method_up"), pct("generated_pt_shape_up"), ov,
    up, down
  )
}).flatten()
