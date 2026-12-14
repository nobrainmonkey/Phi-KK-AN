# Eleven-point reference for the pair pT prior

The fit uses four coherent and seven incoherent cross sections. The interval
0.01–0.09 (GeV/c)² is excluded. The fit compares bin averages and uses diagonal
statistical errors. The Woods–Saxon diffuseness is 0.535 fm. Both shapes use
the same fixed low-pT interference parameters from the coherent ρ⁰ sample.

- [Input points](data.tsv) give pair pT² edges in (GeV/c)² and dσ/dpT² with
  statistical errors in mb/(GeV/c)².
- [Fit report](joint_fit.txt) and [plot](joint_fit.pdf) give both fits from
  [joint_fit.C](../joint_fit.C). The local ROOT archive is `joint_fit.root`.
- [Prior parameters](prior_parameters.txt) give the full-precision ROOT values
  used by [step 14](../../intermediate/step14_pt_shape_combined.C). The exponential
  slope is b in (GeV/c)⁻². The dipole parameter is Q₀² in (GeV/c)².

This directory is independent of the production output. The 13-point fit does
not update either prior. The 11-point overlap estimates belong to the two
component measurements and do not enter the two inclusive points.
