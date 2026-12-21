# Model assumptions and independent checks

This is a dimensionless mathematical example inspired by questions about STMN2 and NMNAT2. It contains no patient data. Neither feedback of NMNAT2 on its own delivery nor the effectiveness of an intervention is established here. The parameters were chosen to illustrate both persistence and loss of persistence. The project has no clinical use.

## 1. An upper bound for changing speed alone

Consider a path with a fixed amount of cargo entering it. If the transit time is $T$ and activity decays at constant rate $k$, the fraction that arrives active is $p=\exp(-kT)$. If the new time is at least $qT$, with $0<q<1$, the new fraction is at most $p^q$. Differentiating $p^q-p$ gives

$$
p_* = q^{1/(1-q)}, \qquad
\Delta p_{\max} = (1-q)q^{q/(1-q)} .
$$

Assume every moving segment takes 80% of its previous time and each pause is unchanged. For a path that spent a fraction $w$ of the original time paused, $q=0.8+0.2w$. With $w=0$ the largest possible gain is 8.192 percentage points. With $w=0.5$ it is roughly 3.874 points. The same upper bound applies to a weighted average if path weights stay fixed and the same lower bound on the time ratio holds for each path. A change in mean speed across particles alone does not establish those assumptions.

## 2. A hypothetical feedback model

Let $F$ denote the influx to the modeled segment, $N$ the amount of active enzyme at the end and $d$ its local loss rate. Set $x=dN/F$ and $\tau=dt$. We assume constant $F,d>0$. The fraction delivered is

$$
P(x)=e^{-m/a}\left[r+(1-r)e^{-c/(ax)}\right],\qquad
\frac{dx}{d\tau}=P(x)-x .
$$

The common loss term is $m=0.10$. A fraction $r=0.05$ bypasses the additional $c/x$ loss. The remaining cargo incurs more loss when the distal pool is low. This relation is conjectural. No link from $x$ to neuronal survival, motor function or patient benefit is modeled.

Begin at the lowest equilibrium for $c=0.45$, $a=1$. Temporary support sets $a=2$ for the specified dimensionless duration. In the concurrent cases, $c$ changes to 0.30 at the start of support. In the prior case, it changes when support ends. From time zero on the plots, all cases use $a=1$, $c=0.30$. The no-support control changes $c$ directly. With a response lag $\ell>0$, start $y=x$ and integrate the following equations during both periods.

$$
\frac{dx}{d\tau}=y-x, \qquad
\ell\frac{dy}{d\tau}=P(x)-y .
$$

At baseline the example has three equilibria, approximately 0.04662, 0.12852 and 0.53681. The middle one separates the two basins in the one-dimensional model. The state at the end of support is 0.15398 for a concurrent pulse of length 1.0 and 0.11295 for a pulse of length 0.8. Adding a lag of 0.1 eliminates the switch for the longer example. The lag model has two state variables, so the one-dimensional decision rule no longer applies. Increasing $r$ to 0.07 instead leaves just one equilibrium.

## 3. A check that does not require the specific feedback function

Suppose paths have fixed weights, fixed first-order inactivation rate $k$ and differentiable times satisfying $0\le -d\ln T_i/d\ln x\le 1$. Write $s_i=e^{-kT_i}$ and $P=E[s_i]$. Differentiation and concavity of $-s\ln s$ give

$$
xP'(x)\le E[-s_i\ln s_i]\le -P\ln P.
$$

Thus $-x\ln P(x)$ is nondecreasing. At equilibrium it equals $-x\ln x$, which is strictly decreasing on $[1/e,1]$. There can be at most one equilibrium in that interval. A lower steady state already at or above $1/e$ rules out a second, higher one under these assumptions. A value below $1/e$ does not establish bistability.

This is a statement about steady states in a fixed model, not a biological threshold. Changing the entry flux, local synthesis, route weights or transit-time dependence can invalidate the argument.

## 4. A comparison without feedback

Sections 4–6 use a separate model. The numerical values are synthetic. There is no fit to the imaging data in sections 7–8. A pause here means a *reversible* delay, with an active molecule eventually able to resume its journey if it survives. Permanent trapping, changes in loading, backward motion, local synthesis, additional paths and positive feedback would require new terms.

Active material enters one segment at a constant rate $F>0$. A fraction $0<c\le1$ waits. The rest passes straight through. Let $T$ be the work required to leave the waiting state, expressed in units of baseline waiting time, with $0<T<\infty$ almost surely. Its distribution is unchanged. Progress accumulates at rate $u$, normally 1, and first-order loss of activity while waiting has rate $k>0$. Inactive material is not counted. Set $L(s)=E[\exp(-sT)]$.

S lowers the loss rate to $k/a$ at unchanged progress. R increases progress to $a$ at unchanged loss, where $a>1$. Neither changes entry, capture or the other rate. Let $J$ be the outgoing amount still active per unit time and $B$ the amount still active while waiting. Stationarity gives

$$
J_0=F[1-c+cL(k)],\qquad J_* = J_S^{\rm on}=J_R^{\rm on}=F[1-c+cL(k/a)].
$$

The stationary balance of active material is $F-J=k_{\rm on}B$. Hence $B_S=aB_R$, despite equal outflow. The two effects cannot be distinguished by the plateau alone. A secondary reduction in loading to $bF$ scales $J_*$ to $bJ_*$. In the example the break-even value $J_0/J_*$ is 0.875. This is a sensitivity calculation outside the fixed-entry comparison.

The gain for a captured unit is $e^{-kT/a}-e^{-kT}$. It tends to zero for very short or very long waits. Differentiation gives its maximum at $kT=a\ln(a)/(a-1)$, equivalent to two baseline half-lives when $a=2$. No time in seconds is inferred. Even for arbitrary waiting-time mixtures the gain relative to total input is at most $c(1-1/a)a^{-1/(a-1)}$. Nothing in the fluorescence images identifies $c$ or $k$.

## 5. A finite-window test of the two mechanisms

Assume each change has been held to stationarity. At $t=0$ the direct effects stop instantly for both new and previously waiting material. There is no residual action. Denote progress before removal by $u_S=1$ and $u_R=a$. For $t\ge0$ define

$$
A(t)=E[{\bf 1}_{T\le t}e^{-kT}],\qquad
Q(t)=E[{\bf 1}_{T>t}e^{-kt-(k/a)(T-t)}].
$$

Then

$$
J_i(t)=F\left[1-c+c\left(A(t)+Q(t)/u_i\right)\right].
$$

For $T\le t$ the departing material entered after removal. For $T>t$ it entered at $(t-T)/u_i$ and experienced $T-t$ units of work under support. Differentiating its entry time with respect to the exit time gives the essential factor $1/u_i$. Values at jumps are right limits.

For each fixed $T$, the two pieces of $J_S$ agree at $t=T$. Before that point the old contribution has derivative $-k(1-1/a)$ times itself, and afterwards the new contribution is constant. Integration over $T$ gives a continuous $J_S\ge J_0$, $J_S\ge J_R$, and for **every** window $0\le u<v$,

$$
\boxed{J_S(u)-J_S(v)= k\int_u^v [J_S(t)-J_R(t)]\,dt.}
$$

The result allows atoms in the distribution. In particular the total area between the curves is $(J_*-J_0)/k$. Disagreement between windows with appreciable area challenges the joint assumptions. Agreement does not uniquely identify the mechanisms. The difference may be too small to estimate reliably, and unrelated exponential transients can mimic this pattern.

### Terminal amount is a separate observable

Let $N_i'=J_i-dN_i$ with common loss $d>0$ and $N_i(0)=J_*/d$. Differentiating $N_S'+k(N_S-N_R)$ gives $-d$ times that expression almost everywhere. Its initial value is zero. Thus the same window identity holds for $N$ in place of $J$. This requires the initial conditions as well as the shared linear terminal dynamics.

Write $h=J_S-J_0$, $z_i=N_i-J_0/d$. Then $h,z_S\ge0$ and

$$
z_R=h/k+(1-d/k)z_S .
$$

If $d\le k$ then $N_R$ never drops below its baseline. If $d>k$ and the matched gain is positive, it must do so at some time. Indeed $0\le e^{kt}h(t)\le Fc\,\Pr(T>t)\to0$. Convolving this bounded function with the decaying exponential of rate $d-k$ gives $e^{kt}z_S(t)\to0$, including the decaying initial term. Were $z_R$ always nonnegative, $(e^{kt}z_S)'=k e^{kt}z_R$ would be nonnegative despite a positive initial value and zero limit. This contradiction proves the claim. The comparison concerns enzyme amounts only. It is not a threshold for neuronal function.

## 6. Numerical examples and ways to break the prediction

For exponentially distributed work of rate $r$, the baseline outflow is $F[1-c+cr/(r+k)]$. After withdrawal, $B'=Fc-(r+k)B$ and $J=F(1-c)+rB$. With $F=r=k=1,\ c=0.6,\ a=2$,

$$
J_S(t)=0.7+0.1e^{-2t},\qquad J_R(t)=0.7-0.1e^{-2t}.
$$

For $d=1$ the terminal excess under R is $0.1e^{-2t}$. For $d=2$ it is $0.1e^{-2t}(0.5-t)$. The code evaluates the exponential convolution with a continuous limit at $d=r+k$. Tests integrate the coupled active and terminal pools independently using DOP853.

- **The same plateaus can mask opposite intermediate signs.** On the four support points $T=(0.25,0.5,2.5,3)$ choose probabilities matching $E[T]=1$, $L(1/2)=2/3$ and $L(1)=1/2$. The positive weights are solved in `revisit.py`. Both this distribution and the exponential give identical plateaus, initial outflows and total area between the curves. At $t=0.6$ the R outflow is 0.70402 in this mixture and 0.66988 for the exponential, on opposite sides of 0.70.
- **Equal short pulses can reverse the ordering.** Start at baseline, apply each change for duration $D$ and take $T>aD$ deterministic. The captured material emerging immediately after removal entered before either pulse. Its surviving fractions are $\exp[-k(T-(1-1/a)D)]$ for S and $\exp[-k(T-(a-1)D)]$ for R. At $T=5,D=k=1,a=2$ the latter is larger. This violates the stationary-start assumption and is not a contradiction.
- **A lasting difference requires other explanations.** Both mechanisms converge to the same baseline here. Continued direct action, changes in input, selection of surviving axons or true feedback may all change that prediction. The feedback model in sections 1–3 is just one alternative.

## 7. Descriptive analysis of Figure 6

The source is [Beccari et al., PNAS (2025), Fig. 6 and supplement pp. 22–23](https://doi.org/10.1073/pnas.2502294122). The [deposited dataset](https://doi.org/10.5281/zenodo.15346391) is CC BY 4.0. The [manifest](figure6_sources.json) identifies the exact workbook and ten kymographs. The derived statistics are exploratory, chosen after inspection. They describe the deposited examples of tagged NMNAT2 in cultured human iPSC-derived motor neurons comparing wild type (WT) with STMN2 knockout (KO). They do not measure a treatment response.

Use worksheet Figure6, first taking the unweighted mean of G7:J7 (WT) or G8:J8 (KO) for percent moving, K7:N8 for the complementary percentages, and G3:J4 for the anterograde percentages. Omit one value per group in all 16 combinations for a sensitivity range. The speed columns are A3:A507 and B3:B209 for anterograde tracks, C3:C220 and D3:D98 for retrograde magnitudes. Each record has equal weight within its own column. The source uses the slope between track endpoints. This need not be an instantaneous moving speed. We lack a key linking the speed records to individual replicates. No inferential tests on pooled tracks or products of separate marginal summaries are used.

### Dependence on the distribution of speeds

As a conditional scenario, assign a common path length $D$ and treat each recorded forward speed $v$ as constant over it. Compute $M_g(s)=E_g[e^{-s/v}]$ where $s=kD$ has units of speed. There is no separate pause term, estimated path length or biological calibration. The speed contrast $D_M=M_{WT}-M_{KO}$ has a maximum of 0.078675 at $s=0.55586$ µm/s. Substituting one mean speed per group gives 0.101011 at 0.93952 µm/s. Scaling all KO records by the WT/KO mean speed ratio and comparing this artificial group with the original KO gives 0.064734 at 0.53325 µm/s. These are distinct comparisons at different optima.

To verify a global maximum rather than a maximum on a selected grid, let $U=1/v$ and

$$
H(t)=E_{KO}[U(t-U)_+]-E_{WT}[U(t-U)_+].
$$

This piecewise-linear transform is unrelated to the position score below. At each knot $U$ the slope changes by the signed empirical weight times $U$. With exact rational input from the spreadsheet, the empirical contrast has 705 distinct knots. One initial zero is followed by 538 negative and 166 positive heights, and the final slope is positive. So $H$ changes sign once, from negative to positive at some $t_0$. The other two contrasts are checked separately, including the linear tail.

For $s>0$ the derivative satisfies $D_M'(s)=s^2\int_0^\infty e^{-st}H(t)\,dt$. The derivative of $e^{st_0}D_M'(s)/s^2$ is strictly negative because $(t_0-t)H(t)\le0$ with strict inequality on a set of positive length. There is at most one stationary point. The sign change of $D_M'$ is bracketed numerically and its root found by Brent's method. The contrast vanishes at zero and at infinity.

## 8. Position statistics with and without time order

Treat the rows of each TIFF as ordered samples, not seconds. Along space only, subtract a Gaussian smooth of standard deviation 12 pixels from a smooth of 1.5 pixels (SciPy reflect boundaries). In each row mark the brightest $m$ positions, 10% of the width rounded to the nearest integer with ties to even. Reject ties at the selection boundary. There are none in the deposited examples for the settings used. Let $n$ be the number of rows, $p$ the exact fraction of selected positions per row and $b_j$ the number of rows marking position $j$.

1. **Two endpoints.** For lag $g$, sum the intersections of the selected sets at $i$ and $i+g$ over all starts and divide by $(n-g)m$ to obtain $q_g$. Report $H_g=(q_g-p)/(1-p)$. Under a uniform permutation of rows, the expected $q_g$ at any positive lag is $\sum_j b_j(b_j-1)/[n(n-1)m]$. Its normalized version $H$ is insensitive to row order. At $g=64$ the KO minus WT differences are 0.30022 for $H_g$, 0.29074 for $H$, and 0.00948 for $H_g-H$. A long dwell can also create a spatial preference, so the subtracted component is not purely background.
2. **Whole window.** Require a position to be selected in *every* row from $i$ through $i+g$. Divide the number of such starts by $(n-g)m$ for $C_{g+1}$. The exact expectation after shuffling the rows is

$$
C^{\rm perm}_{g+1}=\frac{1}{m}\sum_j
\frac{\binom{b_j}{g+1}}{\binom{n}{g+1}}.
$$

The reported excess is $C-C^{\rm perm}$. We use 65 rows as an exploratory long window and include 9, 17, 33 and 97 rows in the JSON. For the block control, restrict to the first or last 160 rows and reorder five blocks of 32, leaving their interiors intact. Each 65-row window spans three consecutive blocks. Averaging all 60 ordered triples and all 32 offsets exactly reproduces the average over the 120 block orders, verified against enumeration.

- **Sensitivity.** Vary the selected fraction (5, 10, 20%), smoothing (0, 1.5, 3 pixels) and background subtraction (off, 12, 24 pixels) in all 27 combinations. The KO minus WT excess ranges from 1.03 to 11.23 percentage points. Separately crop 32 pixels per side after filtering, or subtract each filtered column's temporal median before ranking. The latter shrinks the difference to 0.048 points. It can remove both fixed artifacts and real sustained signals.
- **Units of analysis.** Average each score over five files per group. A sensitivity analysis first averages within filename numbers 22 and 23 (WT), 32, 34 and 35 (KO), then weights the numbers equally. These identifiers are not established biological replicates. The images are not matched to the workbook records. No random sampling, independence, particle identity, direction, enzymatic activity or flux is inferred. Permutations are descriptive controls, not group significance tests.

## 9. A separate injury endpoint and its arithmetic ceiling

[Figure 7E](https://pmc.ncbi.nlm.nih.gov/articles/PMC12130871/figure/fig07/) reports the first 24 hours after axotomy in two independent differentiations. In worksheet Figure7, rows 3–6 give WT, KO, KO with the tubulin-binding-null variant and KO with WT STMN2 reintroduced before injury, respectively. Columns K:L, M:N and O:P report percentages regenerating, stalled without fragmentation, and fragmented. The two values in each category are kept separate. No linkage to Figure 6 tracks or images is implied. There is no NMNAT2 adjunct arm in this comparison.

Keep the denominator fixed. Let $s$ and $f$ be the stalled and fragmented fractions. To avoid a 0.01 percentage point rounding discrepancy, take the starting regrowing fraction as $1-s-f$. If fractions $x$ of stalled and $y$ of fragmented axons were reassigned to regrowth, while previously regrowing axons stay in that category, the resulting fraction would be

$$
1-(1-x)s-(1-y)f.
$$

With $x=0$ this cannot exceed $1-s$. The most favorable KO ceiling is $1-0.5140=0.4860$. The lower WT value is 0.6296. Even allowing rounding by 0.005 percentage points on both inputs, the gap would be at least 14.35 percentage points. Given a target $g$, the required share of stalled axons is bounded below by

$$
x \ge \max\{0,1-[(1-g)-(1-y)f]/s\}.
$$

A value greater than one would mean the target is infeasible under the stipulated changes. The JSON field `separate_Fig7E_24h` takes all four KO–WT combinations without assuming matching. For $y=1$ the required share ranges from 27.94% to 39.40% using the displayed numbers. This is an optimistic accounting exercise, not an estimated probability of rescue, a causal attribution, or a bound on the performance of a real therapy that could also change stalling. The WT STMN2 reintroduction arm has 71.59% and 70.48% regrowing. This endpoint on its own provides no apparent shortfall to motivate an adjunct. The experiment cannot establish sustained neuromuscular function or the equivalence of groups.

## 10. Several waits separated by travel

The finite-window test in section 5 survives a more general geometry. Consider a route with constant active input weight $F$. Each stage $i$ has a positive baseline wait $T_i$, loss hazard $k_i>0$, matched factor $a_i>1$ and a fixed nonnegative travel time after the wait. Each path is specified independently of the interventions. Waiting times and travel times may be correlated within a path. Travel survival is the same in both conditions and can be included in the path weight. There is no congestion, change in branching, or feedback. The same stationary starts and instantaneous, simultaneous withdrawal apply to every stage.

Let $D_i$ be the time from the end of wait $i$ to the outlet at baseline, including all later waits and runs. Looking back from an exit at $t\ge0$, the work in wait $i$ completed after withdrawal is

$$
r_i(t)=\min\{T_i,\max(0,t-D_i)\}.
$$

Before withdrawal the survival factor for each unit of work in this wait is the same under both mechanisms. After withdrawal the hazard per unit of work increases from $k_i/a_i$ to $k_i$. The S output is

$$
j_S(t)=F\exp\left[-\sum_i k_iT_i/a_i-\sum_i k_i(1-1/a_i)r_i(t)\right].
$$

At withdrawal, the material exiting at time $t$ was in wait $i$ if $D_i\le t<D_i+T_i$. There the pre-withdrawal steady flux per path was equal, while the linear density in baseline work coordinates under R was lower by the factor $1/a_i$. Equivalently, the derivative of entry time with respect to exit time is $1/a_i$ under R only in that interval. Thus $j_R=j_S/a_i$ there, and $j_R=j_S$ in a run or after the entire route has turned over. These are right limits. Only **one** density factor applies to a given exit, even on a route with many stops.

It follows that $j_S-j_R\ge0$ and $-j'_S=k_i(j_S-j_R)$ inside a wait window. Both sides vanish in a run. Integrate first and then sum or average over routes with fixed nonnegative weights. Let $J$ denote the resulting total flux and $A=\int_u^v(J_S-J_R)\,dt$. For $0<k_{\min}\le k_i\le k_{\max}<\infty$,

$$
k_{\min} A \le J_S(u)-J_S(v) \le k_{\max} A .
$$

This reduces to the exact identity for common $k$. When $A>0$, the ratio of drop to area is a weighted average of the contributing rates, with weights proportional to their gap areas. It is undefined for $A=0$. With a common downstream linear pool starting at its matched steady amount, the bounds carry over to that amount by convolution with a nonnegative exponential kernel. The **undershoot criterion** in section 5 needs additional control of the travel-time tail. Do not apply it to arbitrary mixtures of long transit delays.

In the example the source-side wait has $(T,k,a)=(1,0.5,2)$ and is followed by 0.75 units of travel. The outlet-side wait has $(0.5,2,2)$ and is followed by 0.25 units. The two fluxes separate on $[0.25,0.75)$ and $[1.5,2.5)$. Their gap vanishes between these windows. Drop divided by area is 2 over $[0,1]$, 0.5 over $[1,3]$ and approximately 1.13454 over $[0,3]$. The apparent rates describe this synthetic example only. Multiple peaks do not imply multiple anatomical sites. The tests cross-check this backward calculation against independent forward tracking of entering cohorts and numerical integration over heterogeneous routes.

## 11. Protect only material that is still waiting

### Why compare timing within an individual pause?

This is a new stationary calculation, separate from stopping support in sections 4–6 and 10. It concerns **time since each cargo started waiting**, not administration time. No molecule is known from this analysis to implement the rule. The objective is the active outflow from a cohort entering one reversible wait, per unit of its original active input. Movement outside the wait is unchanged. Fixed, action-independent travel survival may be absorbed into the weights. We assume no response of future transport to arrival.

Let $H>0$ be the full reversible wait in units of the baseline **activity half-life during the wait**. If the baseline loss rate is $k$, then $H=kT/\ln 2$. The clock is dimensionless. [Summers et al.](https://doi.org/10.1073/pnas.1806933115) measured protein turnover in a different system. That is insufficient to calibrate the loss of activity of waiting cargo in human motor neurons. A bright column of an image does not establish $H$ either.

Suppose protection halves the subsequent loss rate, while a one-off cost leaves only a fraction $0<b\le1$ of the affected active material deliverable. Start with **immediate** action on all material. Put $X=2^{-H/2}$. Untreated and protected steady outputs per input are $P=E[X^2]$ and $bE[X]$. Protection improves delivery exactly when $b>b_*$, where

$$
b_*=\frac{E[X^2]}{E[X]}=E[X]+\frac{\operatorname{Var}(X)}{E[X]}
\ \ge\ \sqrt P\ \ge\ 2^{-E[H]/2}.
$$

The bounds follow from nonnegative variance and Jensen's inequality. They are sharp at a fixed wait. If $b=0.9$, mean waiting must exceed $-2\log_2(0.9)\approx0.304$ activity half-lives and $P$ must be below $0.81$. Neither condition suffices alone. If mean waiting is only 1/60 of a half-life, even the most favorable distribution cannot tolerate a uniform loss of 0.576% or more (rounded boundary). This calculation also applies to a uniform reduction in initial loading for immediate action.

### Selection without knowledge of the future

If a one-off cost is paid **only at activation**, short waits can escape that cost. Assume that an effect starts after a delay $t$ only if the cargo is still waiting. Earlier losses cannot be reversed. A wait ending at the boundary is untreated. The output per original input is

$$
P_t=E[{\bf 1}_{H\le t}2^{-H}+{\bf 1}_{H>t}b\,2^{-(H+t)/2}].
$$

Conditional on $H>t$, define $R_t=H-t$ and $L_t(s)=E[e^{-sR_t}\mid H>t]$. Put $K=\ln 2$ and $q=K/2$. When any material is still waiting,

$$
P_t-P=\Pr(H>t)2^{-t}\left[bL_t(q)-L_t(K)\right].
$$

The **remaining** wait determines the sign. Time already spent waiting reduces the amount still available. The trigger has no access to the future departure time. If protection is costless ($b=1$), immediate protection is at least as good on every path. If the only cost is incurred upstream on every path regardless of whether the effect starts, delaying the same protection cannot improve on immediate action either. In particular, moving the trigger cannot undo a loss of loading at entry.

| Distribution of waiting times | Baseline | Immediate | Fixed delay 0.5 | Random delay of mean 0.5 |
| --- | ---: | ---: | ---: | ---: |
| All wait 0.4 | 0.75786 | 0.78350 | 0.75786 | — |
| 80% wait 0.1 and 20% wait 1.6 | 0.81240 | 0.79886 | 0.83336 | — |
| Exponential, mean 0.4 | 0.78293 | 0.79042 | 0.78445 | 0.78581 |
| Mixture of exponentials, same weights and class means as row 2 | 0.84297 | 0.81167 | 0.85357 | 0.84737 |

All four rows have mean 0.4 and use $b=0.9$. Compare across columns **within** rows. In row 4 the random delay increases delivery by 0.4400 percentage points of the original input. A further uniform multiplier $g$ on initial loading removes that gain if $g\le0.842973/0.847373\approx0.99481$. These figures are stress tests based on chosen values, not effect-size predictions.

### Continuous distributions and an imperfect clock

For exponential classes of exit rate $r_j$ and weight $w_j$, memorylessness gives

$$
P_t-P=\sum_j w_j e^{-(r_j+K)t}
\left[b\frac{r_j}{r_j+q}-\frac{r_j}{r_j+K}\right].
$$

With a single class, changing delay cannot change the sign. With several classes, short waits lose weight more quickly. In a two-class mixture with a negative fast component and a positive slow component, an initially negative change crosses zero once and approaches zero from above. This effect depends on heterogeneity and the sign of the component gains. For an independent exponentially distributed activation delay of mean $m$, replace the exponential prefactor by $1/[1+(r_j+K)m]$. The test suite also solves the two stationary pool balances directly for this case.

A more general restriction follows from the density $f$ of $H$. If $f$ is log-concave on its support, later activation cannot turn an initially negative change positive. To see this, the break-even value $L_t(K)/L_t(q)$ is the mean of $e^{-q x}$ under a density proportional to $e^{-q x}f(t+x)$ for $x>0$. For $t_2>t_1$, the ratio $f(t_2+x)/f(t_1+x)$ is nonincreasing on the overlap, with any additional support at smaller $x$. Thus the tilted residual wait becomes stochastically smaller and the break-even value is nondecreasing. A positive mixture of exponential densities has **log-convex** density, with the reverse ordering. This restriction is about density shape, not simply the fraction of vesicles classified as paused.

Only the model-level comparison is established. The images do not measure distributions of completed waits, enzyme activity loss in those waits, the activation cost or selectivity. The examples omit permanent trapping, changes of route, and feedback. The assumptions, thresholds and magnitudes should not be interpreted as clinical guidance.

## 12. A separate ordinal functional endpoint in mice

[Beccari et al., Fig. 1D](https://pmc.ncbi.nlm.nih.gov/articles/PMC12130871/) reports grasping after mouse sciatic nerve injury. This analysis uses only the tab "Figure 1 - Behavioral" in the same [workbook](https://doi.org/10.5281/zenodo.15346391). Rows 3–9 are pre-injury and weeks 1–6. The injured left-side blocks start at B, P and AD, and the uninjured right-side blocks at AR, BF and BT. Each spans 14 columns with 12, 14 and 12 numeric entries for WT, heterozygotes and knockout respectively. These are counts of records. The behavioral table has no individual IDs. No animal sample size is inferred from the separate junction images or their caption.

Scores are ordinal. Thresholds 1, 2 and 3 distinguish any toe curling, at least weak grasp, and normal grasp. We count the fraction reaching each threshold, allowing overlap. All right-side values and all baseline values are 3. No equal spacing of the four grades is assumed. The raw counts for every week are in grasping.json. We do not pool records across weeks, infer individual transitions, link grip force to the scores, or pair scores to junction images.

For a conditional question, suppose both weeks cover the same $n$ units exactly once. If $a$ and $b$ reach a given threshold at weeks 5 and 6, respectively, the number reaching it at **both observations** lies in

$$
[\max(0,a+b-n), \min(a,b)].
$$

These limits follow by counting the union and are attained by minimizing or maximizing overlap. Tests enumerate all pairings of binary sets up to seven units, up to relabeling. For knockout records at threshold 2 the limits are 0 to 1 out of 12, even though 4 out of 12 reach it at week 6. The interval is neither a confidence interval nor an estimate of continuous performance between observations. Weeks and thresholds were compared after inspecting the data. No treatment, mechanism, or ALS patient outcome was tested in these records.
