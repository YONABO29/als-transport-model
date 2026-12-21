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
