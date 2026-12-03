# Signed zero-bias remainder: exact recombination and continuation

Date: December 3, 2026.

Reviewed baseline: [PR #6](https://github.com/long-mathematics/bounded-batch-discovery/pull/6), commit [b06dc8d2e599b43da5de61774b3c78e3ce4e9f7b](https://github.com/long-mathematics/bounded-batch-discovery/commit/b06dc8d2e599b43da5de61774b3c78e3ce4e9f7b).

**Status.** This research note records exact identities, a counterexample to a proposed inference from scalar coupling budgets, and a consequence of B1's moment theorem. It does not prove the optimal threshold-uniform higher-coverage rate on arbitrary pair graphs. The counterexample is scalar-monotone and does not use the manuscript's coordinatewise monotone, incidence-preserving switch. The moment consequence depends on the new B1 theorem; it is not an independent proof or audit of that theorem.

## 1. Scope and motivation

The [pair manuscript](../papers/pair_indicator_coupling.tex), section “The general coupling remainder”, and the [incidence-bridge note](incidence_bridges.md), Section 5, isolate an endpoint covariance and a length-weighted crossing term. The [December 2 audit](../audit/incidence_normal_approximation_2026-12-02.md) already recommends testing the signed difference between the ordinary and zero-bias CDFs on graphs with unrestricted pair intensities. The exact recombination below makes that target explicit.

The discussion of Pagano's Cohen–Lenstra arguments suggested combining contributions before discarding their signs. No arithmetic character-sum lemma or Cohen–Lenstra theorem is used here. The zero-bias transformation itself is classical: see Goldstein and Reinert, [Stein's method and the zero bias transformation with application to simple random sampling](https://arxiv.org/abs/math/0510619).

Keep the completed and open problems separate:

| Problem | Status at the reviewed B1 head |
|---|---|
| Optimal Poissonized first-discovery rate | Established in the existing optimal-rate manuscript. |
| Higher coverage on every pair graph | B1 supplies a threshold-uniform CLT with a logarithmic rate and fixed-order moment estimates. |
| Optimal threshold-uniform higher-coverage rate on every pair graph | Open. This note concerns this gap. |
| Fixed-sample first discovery for iid nonnegative singleton/pair batches | B1 supplies the optimal order with actual variance. |
| Iid nonnegative batches with at most $b$ positive-weight species | B1 supplies a rate with a factor $\log(b+2)$. Removing this cardinality dependence is separate work. |
| Fixed-sample higher thresholds; optimal general signed or nonidentical results | Not supplied by the preceding first-discovery theorem. |

Here “supplies” refers to a proof in a research draft, not external peer review or formal verification. The merged pair manuscript incorporates the signed criterion in Section 7. The three revised papers and their Hexagon receipts are listed in the [submission records](../README.md#hexagon-submissions-and-revisions).

## 2. Exact signed recombination

Use the pair manuscript's notation. Let

```math
Y=\sum_i h_i I_i,\qquad \mu=\mathbb EY,\qquad V=\mathrm{Var}\,Y\gt 0,
```

where the indicators have means $p_i$, with $q_i=1-p_i$ and $\alpha_i=h_i p_i q_i$. Each positive-mean singleton or pair has total nonnegative species weight at most $W$. The independent batch clocks have finite total intensity.

Let the conditional coupling have endpoints $a_i=Y_i^-$ and $a_i+d_i=Y_i^+$, with $d_i=D_i\ge0$. Its two marginals are the laws of $Y$ conditional on $I_i=0$ and $I_i=1$. Choose the upper endpoint with probability $p_i$, independently of the coupled endpoints, and call the resulting count $\widehat Y_i$. The existing identities are

$$
\mathrm{Cov}(Y,f(Y))
=\sum_i\alpha_i\mathbb E[f(a_i+d_i)-f(a_i)],
\qquad \sum_i\alpha_i\mathbb E d_i=V.
$$

Define

```math
B(t)=\sum_i\alpha_i\mathrm{Cov}
\left(d_i,\mathbf1_{\{\widehat Y_i\le t\}}\right),
\qquad
J(t)=\sum_i\alpha_i\mathbb E
\left[d_i\mathbf1_{\{a_i\le t\lt a_i+d_i\}}\right].
```

Retain the signed crossing correction

```math
C_{\rm cross}(t)=\sum_i\alpha_i\mathbb E
\left[(t-a_i-q_i d_i)\mathbf1_{\{a_i\le t\lt a_i+d_i\}}\right].
```

### Proposition 1: the combined remainder

Let $Y^*$ denote the translated zero-bias variable characterized by

$$
\mathrm{Cov}(Y,f(Y))=V\mathbb E f'(Y^*).
$$

Then, with right-continuous CDFs,

$$
\boxed{R(t):=B(t)+C_{\rm cross}(t)
=V(F_{Y^*}(t)-F_Y(t)).}
$$

Equivalently,

$$
\boxed{R(t)=\mathbb E[(\mu-Y)(t-Y)_+]-VF_Y(t).}
$$

The alternative upper-tail form is

$$
R(t)=V(1-F_Y(t))-
\mathbb E[(Y-\mu)(Y-t)_+].
$$

**Proof.** For fixed endpoints put

$$
K_i(t)=(t-a_i)_+-(t-a_i-d_i)_+.
$$

This is the length of the portion of the interval below $t$. Directly, including the cases $t=a_i$, $t=a_i+d_i$ and $d_i=0$,

```math
K_i(t)-d_i\left(q_i\mathbf1_{\{a_i\le t\}}
+p_i\mathbf1_{\{a_i+d_i\le t\}}\right)
=(t-a_i-q_i d_i)\mathbf1_{\{a_i\le t\lt a_i+d_i\}}.
```

The probability measure obtained by weighting the ith coupling by $\alpha_i d_i/V$ and then taking a uniform point on its interval is the translated zero-bias law. Zero-length intervals have zero weight. Consequently $\sum_i\alpha_i\mathbb E K_i(t)=VF_{Y^*}(t)$. The anchored endpoint has the ordinary Y marginal before the displacement weighting, so its weighted CDF is $F_Y(t)+B(t)/V$. Summing the displayed pointwise identity proves recombination.

Apply the covariance identity to $`f(y)=(t-y)_+`$. Since the zero-bias law is absolutely continuous, its probability of the derivative's corner is zero. This gives $`VF_{Y^*}(t)=\mathbb E[(\mu-Y)(t-Y)_+]`$. Applying the identity to $`(y-t)_+`$ gives the upper-tail form. These expectations are finite for finite $V$. In the present model, $Y$ is bounded by $W$ times the total Poisson count and has all moments. The nonnegative interval integrals and $\sum_i\alpha_i\mathbb E d_i=V$ justify the countable sums. □

In particular, $R$ depends only on the law of $Y$. The choice of a valid monotone scalar coupling can change $B$ and the crossing correction separately without changing their sum.

### Corollary 2: a sufficient single signed target

The pair manuscript's normal Stein argument gives

```math
d_K((Y-\mu)/\sqrt V,G)\le\frac{2}{V}\|R\|_\infty,
\qquad G\sim N(0,1).
```

For completeness, the derivative of the Gaussian indicator Stein solution has total variation at most two. The zero-bias identity writes the normal approximation error as the difference of the expectations of that derivative under the standardized ordinary and zero-bias laws. Integration against their CDF difference gives the inequality.

On each crossing $|t-a_i-q_i d_i|\le d_i$, so $|C_{\rm cross}(t)|\le J(t)$. The old separated criterion follows, but the sharper sufficient target is

$$
\boxed{\sup_t\left|\mathbb E[(\mu-Y)(t-Y)_+]-V\mathbb P(Y\le t)\right|
\le CW\sqrt V.}
$$

This retains cancellation within $B$ and between $B$ and the signed crossing correction. The target remains open for arbitrary pair graphs.

## 3. An exact audit from a finite output law

Suppose $Y$ has distinct support values $y_1\lt \cdots\lt y_s$ and masses $p_j$. Set

$$
A_k=\sum_{j\lt k}(\mu-y_j)(y_k-y_j)p_j.
$$

Then

$$
R(y_k^-)=A_k-V\sum_{j\lt k}p_j,
\qquad
R(y_k)=A_k-V\sum_{j\le k}p_j.
$$

Between successive atoms, $R$ is affine and nondecreasing: its slope is
$`\mathbb E[(\mu-Y)\mathbf1_{\{Y\lt t\}}] =\mathrm{Cov}(Y,\mathbf1_{\{Y\ge t\}})\ge0`$.
It is zero outside the support, apart from its one-sided value at an endpoint. Therefore

```math
\|R\|_\infty=\max_k\max\{|R(y_k^-)|,|R(y_k)|\}.
```

Sorting the support and forming prefix sums of $p_j$, $y_jp_j$ and $y_j^2p_j$ evaluates all these quantities in $O(s\log s)$ arithmetic operations, or $O(s)$ after sorting. Indeed

$$
A_k=\mu y_k P_{\lt k}-(\mu+y_k)M_{\lt k}+Q_{\lt k},
$$

where $P$, $M$ and $Q$ are the three prefix sums. This arithmetic-operation count does not bound the bit complexity of arbitrary rational inputs or the cost of generating the output distribution.

Both sides of each atom are necessary:

```math
R(y_k)-R(y_k^-)=-Vp_k,
\qquad \|R\|_\infty\ge\frac V2\max_k p_k.
```

Thus the target includes an atom-concentration requirement. The [new verifier](../scripts/verify_signed_remainder.py) implements this audit using exact rational arithmetic. The existing pair verifier already compares stop-loss and switch-interval formulas; this note does not claim those formulas as new.

## 4. A scalar transport counterexample to using only the quadratic budget

This example disproves an implication from scalar coupling identities and budgets. It does **not** disprove the proposed estimate for the manuscript's incidence-preserving common-mark switch.

Take $n$ independent singleton clocks of mean $\log 2$, threshold one and unit species weights. Then

$$
Y\sim\mathrm{Bin}(n,1/2),\qquad W=1,\qquad V=n/4,
\qquad \alpha_i=1/4.
$$

For every indicator, its conditional totals have the laws of $S$ and $S+1$, where $S\sim\mathrm{Bin}(n-1,1/2)$. Put $r_k=\mathbb P(S=k)$. The natural scalar coupling transports mass $r_k$ from $k$ to $k+1$, with displacement exactly one.

Let $m$ be any even integer at least two, and set

$$
n=m^4,\quad a=(n-m)/2,\quad b=(n+m)/2,\quad
\varepsilon=1/(4\sqrt n)=1/(4m^2).
$$

Modify the same scalar coupling for each $i$:

1. Remove mass $\varepsilon$ from every transition $k\mapsto k+1$ with $a\le k\lt b$.
2. Add mass $\varepsilon$ to the transition $a\mapsto b$.
3. Add mass $\varepsilon$ to every diagonal transition $k\mapsto k$ with $a\lt k\lt b$.

The removed masses are available for every such $m$. To see this without an asymptotic estimate, write $n=2q$ and $d=m/2-1$. The modal binomial probability is

$$
r_{q-1}=r_q=\binom{2q}{q}/4^q\ge1/(2\sqrt q).
$$

The inequality follows by induction, since the ratio of consecutive central probabilities is $(2q+1)/(2q+2)\ge\sqrt{q/(q+1)}$. Also

$$
\frac{r_a}{r_{q-1}}=
\prod_{s=1}^{d}\frac{q-s}{q+s}
\ge 1-\frac{d(d+1)}q\ge\frac78.
$$

The product estimate uses $\prod_s(1-u_s)\ge1-\sum_su_s$ for $0\le u_s\le1$ and $2s/(q+s)\le2s/q$. The last inequality follows from $d(d+1)/q\le1/(2m^2)\le1/8$. Symmetry and unimodality now give $r_k\ge7/(8\sqrt{2n})\gt \varepsilon$ for all $a\le k\lt b$.

The modification preserves every row and column sum. Its displacement $D$ remains nonnegative, and

$$
\mathbb ED=1,\qquad
\mathbb ED^2=1+\varepsilon m(m-1)
=1+\frac{m-1}{4m}\lt \frac54.
$$

Since the conditional marginals are unchanged, the covariance identity remains valid. The aggregate second-moment budget is

$$
\sum_i\alpha_i\mathbb ED_i^2\lt \frac54WV,
$$

stronger than the direct switch's available upper bound $3WV$. However, at $t=a$ the anchored endpoint calculation gives

$$
B(a)=\frac{n\varepsilon(m-1)}8,
\qquad
J(a)=\frac n4\left(r_a+\varepsilon(m-1)\right).
$$

Indeed, the only removed transition contributing at $a$ is $a\mapsto a+1$, with anchored weighted mass $\varepsilon/2$. The replacement $a\mapsto b$ has anchored weighted mass $\varepsilon m/2$. All diagonal transitions have displacement zero. The conditional marginal and mean displacement contributions to the covariance are unchanged. The crossing calculation is the same without the factor $1/2$.

It follows that

$$
\frac{B(a)}{W\sqrt V}=\frac{m-1}{16}\longrightarrow\infty,
\qquad
\frac{J(a)}{W\sqrt V}\ge\frac m8\longrightarrow\infty.
$$

The coupling-invariant combined remainder stays at the required scale. Using the natural coupling, for integer $k$ and $k\le t\lt k+1$,

$$
R(t)=\frac n4 r_k(t-k-1/2).
$$

At the atoms, $R(k)=-nr_k/8$ and $R(k^-)=nr_{k-1}/8$, with $r$ outside its support taken as zero. Hence

```math
\boxed{\|R\|_\infty=\frac n8\max_k r_k=O(\sqrt n).}
```

The final order follows, for example, from the elementary central-binomial asymptotic. At $a$ the modified correction cancels the new bias exactly: $B(a)+C_{\rm cross}(a)=-nr_a/8$.

**Interpretation.** The scalar covariance identity, $D\ge0$ and an aggregate quadratic budget at scale $WV$ do not force the separated $B$ and $J$ bounds at scale $W\sqrt V$. The transport has diagonal transitions on which the selected indicator must turn on while another turns off, so it is not coordinatewise monotone. In fact, for this independent singleton model a coordinatewise monotone conditional coupling must have $D\ge1$, and $\mathbb ED=1$ then forces $D=1$. The example therefore isolates precisely which additional incidence structure a separated-bound proof would have to use.

## 5. A weaker signed bound follows from B1's moment theorem

This section is a consequence of the result labelled t:allgraphs in the [B1 pair manuscript](../papers/pair_indicator_coupling.tex). It does not provide another proof of that result or improve its rate.

Set

$$
U=(Y-\mu)/\sqrt V,\qquad \delta=W/\sqrt V,\qquad
L=\log(e+\delta^{-2}),\qquad
\epsilon_L=\sqrt{\log(2+L)/L}.
$$

Assume the B1 moment estimate, for $\delta\le1$,

$$
|\mathbb EU^j-\mathbb EG^j|
\le\delta\exp(Cj\log(j+1)),\qquad j\ge3,
$$

and its read-two moment bound $`\|U\|_p\le C(\sqrt p+\delta p)`$. Let $`U^*=(Y^*-\mu)/\sqrt V`$; do not recenter or rescale it by its own moments. Then

```math
d_K(U^*,G)\le C\epsilon_L,\qquad
d_K(U,U^*)\le C\epsilon_L.
```

**Proof.** For integers $j\ge0$, the zero-bias identity with $f(u)=u^{j+1}/(j+1)$ gives

$$
\mathbb E(U^*)^j=\frac{\mathbb EU^{j+2}}{j+1},
\qquad
\mathbb EG^j=\frac{\mathbb EG^{j+2}}{j+1}.
$$

Thus the zeroth moments agree exactly and, for $j\ge1$, the moment errors are at most $\delta\exp(C'(j+2)\log(j+3))$. In particular the mean and second moment of $U^*$ differ from the normal's by $O(\delta)$. For even $k$ with $\delta\sqrt{k+2}\le1$, the read-two estimate yields

$$
\mathbb E|U^*|^k
=\frac{\mathbb E|U|^{k+2}}{k+1}
\le A^k k^{k/2}
$$

for an absolute $A$ after increasing it. The same moment bound holds for $G$. For sufficiently small $\delta$, choose an even $k$ comparable to $c_0\log(1/\delta)/\log(2+\log(1/\delta))$ and $T=c_1\sqrt k$. Choose the fixed positive constants $c_0,c_1$ sufficiently small.

Taylor expansion through order $k-1$ bounds each characteristic-function remainder on $|t|\le T$ by $2^{-k}(|t|/T)^k$, after reducing $c_1$. The integrated polynomial difference divided by $|t|$ is bounded by

$$
\delta\exp(C''k\log(k+1))\sum_{j=1}^{k-1}\frac{T^j}{j!j}
\le\delta\exp(C''k\log(k+1)+T)\le\sqrt\delta
$$

after reducing $c_0$. The first and second moments of $U^*$ need not match the normal's; including $j=1,2$ in this sum explicitly accounts for them. Esseen's smoothing inequality against the standard normal gives $C(\sqrt\delta+2^{-k}/k+1/T)\le C\epsilon_L$. Enlarge $C$ for the remaining bounded range of $\delta$. The B1 estimate for $U$ and the triangle inequality prove the second assertion. □

For the direct incidence-preserving switch, the existing unweighted crossing bound and quadratic cost give, for any length cutoff $l\gt 0$,

$$
J(t)\le l\sqrt V/2+3WV/l.
$$

Also $J(t)\le V$, since $J(t)/V$ is the mass of a crossing event in the displacement-weighted probability measure. Optimization therefore gives

```math
\frac{\|J\|_\infty}{V}\le\min\{1,\sqrt{6\delta}\}.
```

Recombination and $|C_{\rm cross}|\le J$ now imply

```math
\frac{\|B\|_\infty}{V}
\le C\epsilon_L+\min\{1,\sqrt{6\delta}\},
```

```math
\boxed{\frac{\|B\|_\infty+\|J\|_\infty}{V}
\le C\epsilon_L+2\min\{1,\sqrt{6\delta}\}.}
```

For $0\lt \delta\le1$ the final square-root term can be absorbed into $C\epsilon_L$. Thus the separated signed criterion already tends to zero at the logarithmic scale, conditional on B1. Its optimal $O(\delta)$ scale remains open. Using this consequence in the switching criterion merely recovers the already supplied CLT.

## 6. Verification and the next research tasks

The standard-library verifier [verify_signed_remainder.py](../scripts/verify_signed_remainder.py) and its [report](../reports/signed_remainder_verification.json) use rational arithmetic. The counterexample checks cover m=2,3,4, hence n=16,81,256; the odd-m finite case is an additional numerical identity check, while the all-even-m proof is given above. The checks compare conditional marginals, first and second displacement moments, the exact remainder formulas, one-sided values at atoms and the full supremum. Additional finite laws exercise nonintegral weights and dependent pair incidences. They establish finite algebraic identities; they do not establish an asymptotic uniform bound or turn the scalar transport into an incidence-preserving coupling.

Run `make check-signed-remainder`, or `python3 scripts/verify_signed_remainder.py --output reports/signed_remainder_verification.json`. The checks use explicit failures and remain active with Python optimization enabled. The report records its script hash and Python version.

Separate internal review passes checked the recombination and atom conventions, the transport constants and nonnegativity for every even $m\ge2$, and the moment-transfer consequence. In the last argument the Taylor remainder order must be even, and the polynomial comparison must start at degree one because the zero-bias mean and second moment are not exact Gaussian matches. These checks supplement the proof and do not constitute an external review of B1's underlying moment theorem.

The December proof audits cover the moment and structural estimates and the fixed-sample argument. [Pair and higher-coverage audit](../audit/incidence_normal_approximation_2026-12-02.md) · [Fixed-sample audit](../audit/fixed_sample_incidence_2026-12-02.md)

1. Target the single signed $R$ estimate on arbitrary pair graphs. Use the finite-law supremum audit on small cliques with highly unequal positive intensities, varying thresholds and unequal weights. Track both sides of every atom.
2. If estimating $B$ and $J$ separately, specify the additional coordinatewise or incidence property used. Neither the scalar budget nor unweighted crossings alone supplies the desired cutoff bound.
3. Retain the known star tests: their absolute projected Stein-mass and fourth-cumulant obstructions remain valid even though their normal approximation rate is optimal.
4. Keep fixed-sample first discovery, fixed-sample higher coverage and Poissonized higher coverage as separate proof obligations. No conditioning transfer follows merely from the identities in this note.
