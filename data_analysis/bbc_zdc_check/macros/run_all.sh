#!/bin/bash
# Makes every figure of bbc_zdc_check.pdf from the tuples in data/ and the results/ chain (about 2 minutes, 14 cores).
#   ./run_all.sh           everything
#   ./run_all.sh figures   only draw the figures from what is already in work/
cd "$(dirname "$0")" || exit 1
mkdir -p work build
run() { root -l -b -q -e "gSystem->SetBuildDir(\"$PWD/build\",true)" "$1" 2> /dev/null | grep -v "^Processing\|^Info\|^$"; }
compile() { root -l -b -q -e "gSystem->SetBuildDir(\"$PWD/build\",true); gSystem->CompileMacro(\"$1\",\"k\");" 2>&1 | grep " error"; }

if [ "$1" != "figures" ]; then
    # slim tuples
    run slim_rho.C+ > /dev/null & run slim_phi.C+ > /dev/null & run a2_slim.C+ > /dev/null & run hadronic2.C+ > /dev/null &
    wait

    # Part 1: BBC mode 2
    run rhofit.C+ > /dev/null
    compile rhopt.C; compile rhoside.C; compile rhoshare.C
    for mode in 1 2; do for y in 0.5 1.0; do run "rhopt.C+($mode,$y,0)" > work/rhopt_${mode}_${y}_0.txt & done; done
    for k in 0 1; do run "rhoside.C+($k,0.5,1.0)" > work/rs_$k.txt & done
    for k in 0 1 2; do run "rhoshare.C+($k)" > work/rhoshare_$k.txt & done
    wait
    run line_fit.C+
    for m in g_phi g_zdc g_y g_map g_vz; do run $m.C+ > /dev/null & done
    run phibins.C+ > work/phibins.txt & run target.C+ > work/target.txt & run "side.C+(0.5,1.0)" > work/side_50.txt &
    wait

    # Part 2: A2. MC passes in ten parts
    for m in a2_mc a2_mix0 a2_coh_mc; do
        compile $m.C
        for p in 0 1 2 3 4 5 6 7 8 9; do run "$m.C+($p,10)" > /dev/null & done
        wait
    done
    for shape in 1 2; do   # other generated pT shapes of the coherent phi
        for p in 0 1 2 3 4 5 6 7 8 9; do run "a2_coh_mc.C+($p,10,$shape)" > /dev/null & done
        wait
    done
    run a2_tof.C+ > work/tof.txt
    compile a2_mixtof.C
    for k in 0 1 2; do run "a2_mixtof.C+(1,$k)" | grep "MC true" > work/mixtof_1_$k.txt & done
    run a2_both.C+ > work/both.txt & run a2_rho.C+ > work/rho.txt & run a2_zdc.C+ > work/zdc.txt & run a2_btoy2.C+ > work/btoy2.txt &
    wait
    cat work/mixtof_1_?.dat > work/mixtof.dat

    # numbers quoted in the text
    run a2_corr.C+ > work/corr.txt & run a2_tof59.C+ > work/tof59.txt & run a2_coh_n.C+ > work/coh_n.txt &
    run a2_coh_bins.C+ > work/coh_bins.txt & run a2_pile2.C+ > work/pile2.txt &
    wait
fi

run figures_all.C
run a2_fig.C+ > work/fig11.txt & run a2_fig13.C+ > work/fig13.txt & run a2_coh.C+ > work/fig15.txt & run a2_fig17.C+ > work/fig17.txt &
wait
