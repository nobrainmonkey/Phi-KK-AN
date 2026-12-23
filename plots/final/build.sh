#!/bin/sh
# Draw all publication figures, or specify names, e.g. ./build.sh fig5_rapidity
set -e
cd "$(dirname "$0")"
[ $# -gt 0 ] || set -- fig1_mass fig2_spectrum fig3_incoherent fig4_suppression fig5_rapidity fig6_pileup
for f in "$@"; do
    case "$f" in
        fig2_spectrum|fig3_incoherent|fig4_suppression)
            (cd make_theory && root -l -b -q make_theory.C)
            break ;;
    esac
done
for f in "$@"; do
    rm -f "$f.pdf"
    root -l -b -q "$f.C"
    # embed the fonts, cut the page to the figure, and make a png
    gs -q -dBATCH -dNOPAUSE -dSAFER -dUseCropBox -dAutoRotatePages=/None -sDEVICE=pdfwrite -dEmbedAllFonts=true -sOutputFile=page.pdf -c '<</NeverEmbed []>> setdistillerparams' -f "$f.pdf"
    mv page.pdf "$f.pdf"
    pdftoppm -r 600 -singlefile -png "$f.pdf" "$f"
done
