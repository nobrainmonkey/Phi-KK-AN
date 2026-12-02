= Introduction

In this analysis, we measure coherent and incoherent $phi.alt$ meson photoproduction in ultra-peripheral Au+Au collisions (UPCs) at $sqrt(s_(N N)) = 200 thin "GeV"$ with the STAR detector.
The $phi.alt$ mesons are reconstructed through the charged-kaon decay channel, $phi.alt -> K^+ K^-$.
The data were recorded with the ZDC minimum-bias trigger, so all results are cross sections accompanied by mutual neutron emission of the two nuclei.

The measured quantities are the cross sections in $abs(y) < 0.5$, integrated and differential in the pair rapidity $y$, the pair transverse momentum $p_T$, and $p_T^2$, for two regions of pair transverse momentum:
$ "coherent:" p_T <= 0.1 thin "GeV"\/c, wide "incoherent:" 0.3 < p_T < 0.9 thin "GeV"\/c. $
In each bin the cross section is
$ sigma = N_"corr" / (epsilon_"PID" thin epsilon_(V_z) thin epsilon_"BBC" thin f_(N_"prim") thin L thin cal(B)), $ <eq:xsec_intro>
where $N_"corr"$ is the background-subtracted yield of in-time pairs, that is, pairs from the triggered bunch crossing, corrected for acceptance, reconstruction, and selection efficiency with embedding.
The $epsilon$ factors are efficiencies measured with data: of the kaon identification, of the vertex window, and of the BBC veto.
$f_(N_"prim")$ is not an efficiency but a ratio of data to embedding: it corrects the loss from the two-primary-track requirement that the embedding already contains to the loss seen in data.
For the incoherent sample the identification efficiency depends on the kaon momenta and is applied as a weight inside $N_"corr"$ instead of as a separate factor.
$L$ is the integrated luminosity and $cal(B)$ the branching ratio of $phi.alt -> K^+ K^-$.
The note follows the order in which these ingredients are obtained.

*Data.*
@sec:dataset describes the dataset, the trigger, and the luminosity.
@sec:event_selection gives the event selection and @sec:tracks the track-quality requirement and the kaon identification.
@sec:candidates defines the coherent and incoherent candidates and lists the selections that were considered and not adopted.
@sec:pileup describes the correction for out-of-time pileup, and @sec:yields the extraction of the yields.

*Corrections.*
@sec:efficiencies presents the corrections measured with data: the vertex window, the BBC veto, the kaon identification, and the two-primary-track requirement.
@sec:mc describes the embedding, its event weights and generated spectra, its validation against data, and the resulting efficiency and unfolding.

*Results.*
@sec:xsec gives the cross sections, @sec:systematics the systematic uncertainties and the decision taken for each source, @sec:joint_fit the combined fit of $dif sigma \/ dif p_T^2$ of the two samples, and @sec:theory the comparison with the bSat model.
@sec:summary summarizes the results and the open points.

Track distributions of the selected candidates are collected in @sec:app_tracks, the mass fits in the analysis bins in @sec:app_fits, and the result of every variation in @sec:app_variations.

== Strategy of the Analysis <sec:strategy>

Several features of this measurement differ from earlier STAR UPC vector-meson analyses, and they determine the structure of the analysis.

*Soft kaons, no TOF.*
The $phi.alt$ mass is only $32 thin "MeV"\/c^2$ above the two-kaon threshold, so the decay kaons of a $phi.alt$ at rest have $p approx 127 thin "MeV"\/c$.
They are reconstructed only because of the inner TPC upgrade, they do not reach the TOF, and a UPC trigger with a TOF requirement would not record them.
The analysis therefore uses the ZDC minimum-bias trigger and makes no TOF requirement anywhere in the $phi.alt$ selection.

*Out-of-time pileup has to be removed statistically.*
Without a TOF requirement nothing ties a two-track vertex to the triggered bunch crossing, and 18% of the selected coherent pairs and 12% of the incoherent pairs come from other crossings.
They cannot be rejected pair by pair.
Each pair receives the probability that it is in time, measured with $rho^0$ as a function of the vertex position and the track topology (@sec:pileup), and all yields are sums of these weights.
The same consideration fixes the vertex window, which is centered on the luminous region.

*Low statistics and a background that cannot be fitted per bin.*
The coherent sample has about 40 signal pairs.
The background under the peak is taken from the pairs outside the mass window with one ratio for the whole sample, and the uncertainty of this ratio is obtained by bootstrap and carried as a statistical uncertainty (@sec:yields).
Requirements that would remove the pairs outside the window are not applied.

*Efficiencies from data wherever the simulation is not trusted.*
The embedding is used for what it describes well: acceptance, tracking, and vertex reconstruction in the environment of real events.
The $dif E slash dif x$ response, the BBC activity of the signal event, the rate of additional tracks from other collisions, and the vertex distribution are taken from data (@sec:efficiencies).
The embedding is weighted to the run, rate, and vertex distributions of the data and to $p_T$ spectra measured in data (@sec:mc).

*The BBC veto is not the same for the two samples.*
The BBC signals in photoproduction events come from the breakup of the nuclei and grow with the momentum transfer.
A veto on either side is a moderate, well-measured correction for the coherent sample and a large, poorly known one for the incoherent sample, which uses a veto on both sides only (@sec:bbc_incoh).

*One chain, one place for every cut.*
The complete analysis, from the tuples to the cross sections, is a sequence of macros that read all cut values and method choices from one file.
A systematic variation reruns the whole sequence, so that every calibration that depends on the varied quantity is redone with it (@sec:systematics).
