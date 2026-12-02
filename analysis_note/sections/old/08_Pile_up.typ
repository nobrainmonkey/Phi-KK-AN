= Pile Up Fraction Correction
Out-of-time (OOT) pileup in the STAR TPC happens because the ionization drift time through the TPC gas volume is orders of magnitude slower than the RHIC bunch crossing interval, causing tracks from earlier or later collisions to overlap in the same readout frame as the triggered event.

The STAR TPC measures the longitudinal $z$ coordinate of a hit by multiplying the electron drift time by a calibrated drift velocity $v_d$ relative to the triggered start time $t_0$:

$
  z_"measured" = L_"half TPC" - v_d (t_"arrival" - t_0)
$

where $L_"half TPC" approx 210 "cm"$ is the half-length of the TPC along the beam axis from the central membrane to the endcap readout planes. When an out-of-time collision occurs at a time offset $Delta t = t_"OOT" - t_0$ relative to the triggered event, its ionization electrons are still clocked against the triggered event's $t_0$. This translates the time offset directly into an artificial spatial shift along the beam axis:

$
  Delta z = v_d Delta t .
$

The typical maximum drift time required to clear the chamber at STAR is
$
  t_"drift" = L_"half TPC" / v_d approx 40 "us" .
$
With RHIC operating at a bunch crossing interval of $t_"cross" = 106 "ns"$, the maximum number of overlapping collisions in the TPC is roughly 375 bunch crossings during a single 40 us drift time. 



The expected average number of out-of-time pileup collisions ($\mu$) per TPC frame is governed by the total interaction rate $R_"int" = cal(L) dot sigma_"total"$ 