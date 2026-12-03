# Incidence-preserving Poisson bridges

Date: December 2, 2026.

Reviewed repository baseline: [52cc9e171edd83554d24e965641203191ee2bcaa](https://github.com/long-mathematics/bounded-batch-discovery/commit/52cc9e171edd83554d24e965641203191ee2bcaa).

Status: exact conditioning identities with proofs, followed by open approximation tasks. The identities do not resolve the arbitrary-pair threshold-uniform normal approximation problem.

## Purpose and provenance

The two-arrival conditioning in Adam Guetz's [Cycles of Luce Permutations Along a Temperature Path](https://learnedresponselabs.github.io/papers/luce_cycles_temperature_path.html) prompted this cross-project formulation. The relevant transferable principle is to condition independent clocks at their endpoints and retain the full incidence of each event. The proofs below use classical Poisson conditioning; they do not use any cycle-limit claim.

See the [central clock note](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_augmentation_and_gamma_races.md) for Gamma and several-arrival identities and the [program handoff](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_research_handoff.md) for related work. The [partial-population transfer note](https://github.com/long-mathematics/partial-population-inference/blob/main/research/incidence_bridge_transfer.md) explains the statistical use of the same kernel.

Poisson splitting and conditioning are classical; [Last and Penrose, Lectures on the Poisson Process](https://doi.org/10.1017/9781316104477), provides a standard reference. The purpose here is an exact interface for this repository's shared-batch model.

## 1. Condition batch clocks, preserving species dependence

Start with a finite species set and a finite family of nonempty batch types $C$. For each type, let $N_C(t)$ be an independent homogeneous Poisson process of rate $\alpha_C\ge0$. A batch event increments every species it contains. Define

$$
X_i(t)=\sum_{C\ni i}N_C(t).
$$

Fix a deterministic horizon $T>0$ and condition on all terminal batch counts

$$
M_C=N_C(T).
$$

The conditioning variable is the vector of batch-type counts. The species totals $X_i(T)$ need not determine it.

### Proposition 1: the scalar-time bridge

For $0\le u\le1$, conditional on $(M_C)_C$, the variables $N_C(uT)$ are independent across batch types and

$$
N_C(uT)\mid(M_D)_D\sim\mathrm{Bin}(M_C,u).
$$

Consequently, for indeterminates $z_i$,

$$
\mathbb E\left[\prod_i z_i^{X_i(uT)}\mid(M_C)_C\right]
\quad =
\prod_C\left(1-u+u\prod_{i\in C}z_i\right)^{M_C}.
$$

**Proof.** For one Poisson process, conditional on its total of $m$ events before $T$, the unordered event times are $m$ independent uniforms on $(0,T)$. This follows either by dividing the ordered-arrival density by the Poisson count probability, or by conditioning independent increments on their sum. Exactly the events whose times lie before $uT$ are retained. Their number is binomial.

The original processes are independent, and each conditioned count is a function only of its own process. Thus their conditional bridges remain independent. An occurrence of batch $C$ contributes the monomial $\prod_{i\in C}z_i$ when retained and contributes $1$ otherwise. Multiplication over the independent event times proves the PGF.

This is an independent-binomial statement about batch counts. It does not make the species counts independent.

### Proposition 2: conditional means and covariance

For $u,v\in[0,1]$,

$$
\mathbb E[X_i(uT)\mid(M_C)_C]
\quad =u\sum_{C\ni i}M_C,
$$

$$
\mathrm{Cov}(X_i(uT),X_j(vT)\mid(M_C)_C)
\quad =
(\min(u,v)-uv)\sum_{C\ni i,j}M_C.
$$

**Proof.** For one event time $U$ uniform on $(0,1)$,

$$
\mathbb E[\mathbf 1(U\le u)\mathbf 1(U\le v)]=\min(u,v).
$$

Its contribution to the covariance is therefore $\min(u,v)-uv$. Different event times are independent. An event contributes to both species precisely when its batch contains both. Summing proves the formula.

For $u\le v$, the factor is $u(1-v)$. This formula concerns the raw counts. Covariances of threshold indicators require their joint binomial or multinomial probabilities and are not obtained by applying a threshold to this covariance.

## 2. A complete finite-grid bridge

Take a deterministic grid

$$
0=u_0<u_1<\cdots<u_q=1
$$

and write $p_a=u_a-u_{a-1}$. For each type $C$, the increment vector

$$
\left(N_C(u_aT)-N_C(u_{a-1}T)\right)_{a=1}^q
$$

has the multinomial law with total $M_C$ and probabilities $(p_1,\ldots,p_q)$. These vectors are conditionally independent across $C$.

Let $\Delta X_{i,a}=X_i(u_aT)-X_i(u_{a-1}T)$. Their joint PGF is

$$
\mathbb E\left[\prod_{i,a}z_{i,a}^{\Delta X_{i,a}}\mid(M_C)_C\right]
\quad =
\prod_C\left(\sum_{a=1}^q p_a\prod_{i\in C}z_{i,a}\right)^{M_C}.
$$

**Proof.** Each of the $M_C$ uniform event times chooses exactly one grid interval, with probability $p_a$. Its contribution is the corresponding incidence monomial. Events choose independently conditional on the terminal counts.

This formula can evaluate several thresholds at several times while keeping the same events throughout. Generating an independent binomial variable separately at each time would destroy the nesting of counts and give the wrong temporal covariance.

For a finite observation record, these bridges can also be constructed directly by attaching one independent uniform to each recorded batch occurrence. Identical batch types have distinct occurrences.

## 3. Fixed-size deletion and its relation to thinning

Write $M=\sum_C M_C$. Retain precisely $k$ of the $M$ batch occurrences, uniformly over indexed subsets of size $k$, where $0\le k\le M$. Let $B_C$ be the retained number of occurrences of type $C$. Then

$$
\mathbb P((B_C)_C=(b_C)_C\mid(M_C)_C)
\quad =
\frac{\prod_C\binom{M_C}{b_C}}{\binom Mk}
$$

when $0\le b_C\le M_C$ and $\sum_Cb_C=k$, and the probability is zero otherwise.

Writing $X_i^{[k]}=\sum_{C\ni i}B_C$, the exact retained-count PGF is

$$
\mathbb E\left[\prod_i z_i^{X_i^{[k]}}\mid(M_C)_C\right]
\quad =
\frac{[y^k]\prod_C\left(1+y\prod_{i\in C}z_i\right)^{M_C}}
{\binom Mk}.
$$

**Proof.** Choosing $b_C$ of the indexed occurrences of each type can be done in $\prod_C\binom{M_C}{b_C}$ ways. All $\binom Mk$ retained indexed subsets have equal probability. Expanding the product and collecting the coefficient of $y^k$ gives the PGF.

Bernoulli thinning of every occurrence with probability $u$ produces $K\sim\mathrm{Bin}(M,u)$ retained occurrences. Conditional on $K=k$, every indexed subset of size $k$ is equally likely, since its probability before conditioning is $u^k(1-u)^{M-k}$. Thus the fixed-size kernel is also the scalar-time bridge conditioned on its retained total.

The coefficient identity is exact but does not imply an efficient general algorithm. An unrestricted incidence pattern can require a large multivariate state. Useful computational regimes may include a fixed number of species, bounded separator size, or carefully chosen low-dimensional summaries; their complexity bounds require separate proofs.

For countably many batch types with $\sum_C\alpha_C<\infty$, there are almost surely finitely many events before $T$. Conditional on the terminal record, only finitely many factors are nontrivial, and the same construction applies. Further infinite-mean settings require their own integrability arguments.

## 4. Why species marginals are insufficient

Consider two observed records, each consisting of two batches. The first record has batches $(1,2)$ and $(3)$; the second has batches $(1,3)$ and $(2)$. Every species has terminal count one in both records, and the total number of observations is two. Nevertheless, retaining one observation gives PGFs

$$
\frac{z_1z_2+z_3}{2}
\quad\text{and}\quad
\frac{z_1z_3+z_2}{2},
$$

respectively. Joint deletion probabilities therefore cannot be recovered from the species marginal counts.

The observation schema must retain the incidence set of each event, or an equivalent table of batch-type counts. Applying independent species-level thinning would also incorrectly allow only part of a single shared event to survive.

## 5. A precise approximation target

The [higher-coverage paper](../papers/higher_coverage.tex) already works with independent batch clocks. The [pair-indicator coupling paper](../papers/pair_indicator_coupling.tex), Section “The general coupling remainder”, isolates a more specific unresolved problem than constructing those clocks.

Use that paper's notation. Species $i$ has threshold $r_i$, indicator $I_i=\mathbf 1(X_i\ge r_i)$, weight $h_i\ge0$, mean $p_i$, and variance $v_i=p_i(1-p_i)$. Let $Y=\sum_i h_i I_i$ and $V=\mathrm{Var}(Y)>0$. The total species weight in each positive-rate singleton or pair is at most $W$.

Its monotone conditional switch couples $Y_i^-$ and $Y_i^+$ with the laws given $I_i=0$ and $I_i=1$. Put $D_i=Y_i^+-Y_i^-$ and $\alpha_i=h_iv_i$. Choose the upper or lower environment by an independent coin with probabilities $p_i$ and $1-p_i$; the resulting $\widehat Y_i$ has the original law before weighting by $D_i$. Define

$$
B(t)=\sum_i\alpha_i\mathrm{Cov}(D_i,\mathbf 1(\widehat Y_i\le t)),
$$

$$
J(t)=\sum_i\alpha_i\mathbb E[D_i\mathbf 1(Y_i^-\le t<Y_i^+)].
$$

The existing sufficient criterion is

$$
d_K((Y-\mathbb EY)/\sqrt V,\mathcal N(0,1))
\le\frac{2}{V}(\lVert B\rVert_\infty+\lVert J\rVert_\infty),
$$

and the quadratic switching estimate gives

$$
\int_{\mathbb R}J(t)dt\le3WV.
$$

A bound $\lVert B\rVert_\infty+\lVert J\rVert_\infty\le CW\sqrt V$ would therefore give the desired threshold-uniform Kolmogorov rate on arbitrary pair graphs.

The integral bound alone does not imply the needed supremum bound. The unweighted crossing identity gives only

$$
\sum_i\alpha_i\mathbb P(Y_i^-\le t<Y_i^+)\le\sqrt V/2.
$$

Splitting crossings according to whether $D_i$ exceeds a cutoff $l$ leads to $J(t)\le l\sqrt V/2+3WV/l$, which is weaker than the target after optimization. Moreover, the same paper proves that an absolute conditional Stein-mass fluctuation estimate fails for its direct switch, even on stars. Retaining the sign in $B$ is essential to this proposed route.

A bridge may provide a useful conditioning level for these functions or for an alternative switch. It does not automatically prove the signed bound. The current threshold-uniform star-forest theorem and the arbitrary-overlap higher-coverage bounds remain the applicable proved results until that estimate is supplied.

## 6. Agent launch brief

**First task: build a verified incidence-kernel interface.** Accept an explicit batch-count table, a time grid or retained batch count, and a specified statistic. Return exact rational probabilities in small finite models and a documented sampling interface in larger ones.

Completion criteria:

1. Compare the PGFs with direct enumeration of indexed retained subsets, including repeated batch types, overlapping pairs, a triangle, and the marginal-count counterexample above.
2. Check all conditional means and covariances against enumeration and verify that the finite-grid law marginalizes to the scalar-time law.
3. Check that mixing fixed-size deletion by the binomial total reproduces Bernoulli thinning.
4. State the complexity and support limits of the implementation. Keep exact arithmetic checks separate from numerical approximations.

**Second task: choose one approximation problem.** Either derive a finite-dimensional or functional theorem for a stated class of threshold processes, or use the bridge to analyze the signed $B$ and length-weighted $J$ remainder on an explicitly larger graph class than stars.

For the latter route, completion requires a proved bound with its full dependence on $W,V$, thresholds, and graph assumptions, or a counterexample to the proposed bound or conditioning method. A numerical estimate, the integrated quadratic cost, or a bound on unweighted crossings alone does not close the arbitrary-pair problem.

Keep the independent batch clocks and their shared event marks throughout the derivation. Transfer to fixed sample sizes or to stopping times requires a separate argument suited to that experiment.
