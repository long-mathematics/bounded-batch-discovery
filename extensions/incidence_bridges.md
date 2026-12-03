# Incidence-preserving Poisson bridges

December 2, 2026, with the signed-remainder update of December 3.

Original handoff baseline: [52cc9e171edd83554d24e965641203191ee2bcaa](https://github.com/long-mathematics/bounded-batch-discovery/commit/52cc9e171edd83554d24e965641203191ee2bcaa).

The exact bridge laws below yield a conditional functional limit on fixed species projections. The accompanying pair paper proves a threshold-uniform CLT on every graph with a logarithmic rate. A common mark list also gives the optimal order on graphs with bounded neighborhood independence and comparable pair means. The unrestricted optimal rate remains open. [Research results and audit](../audit/incidence_normal_approximation_2026-12-02.md)

## Purpose and provenance

The two-arrival conditioning in Adam Guetz's [Cycles of Luce Permutations Along a Temperature Path](https://learnedresponselabs.github.io/papers/luce_cycles_temperature_path.html) prompted this cross-project formulation. The relevant transferable principle is to condition independent clocks at their endpoints and retain the full incidence of each event. The proofs below use classical Poisson conditioning; they do not use any cycle-limit claim.

See the [central clock note](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_augmentation_and_gamma_races.md) for Gamma and several-arrival identities and the [program handoff](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_research_handoff.md) for related work. The [partial-population transfer note](https://github.com/long-mathematics/partial-population-inference/blob/main/research/incidence_bridge_transfer.md) explains the statistical use of the same kernel.

Poisson splitting and conditioning are classical; [Last and Penrose, Lectures on the Poisson Process](https://doi.org/10.1017/9781316104477), provides a standard reference. The purpose here is an exact interface for this repository's shared-batch model.

## 1. Condition batch clocks, preserving species dependence

Start with a finite species set and a finite family of nonempty batch types $C$. For each type, let $N_C(t)$ be an independent homogeneous Poisson process of rate $\alpha_C\ge0$. A batch event increments every species it contains. Define

$$
X_i(t)=\sum_{C\ni i}N_C(t).
$$

Fix a deterministic horizon $T\gt 0$ and condition on all terminal batch counts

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
0=u_0\lt u_1\lt \cdots\lt u_q=1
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

Bernoulli thinning of every occurrence with probability $u$ produces $K\sim\mathrm{Bin}(M,u)$ retained occurrences. Conditional on $K=k$, every indexed subset of size $k$ is equally likely, since its probability before conditioning is $u^k(1-u)^{M-k}$. Thus the fixed-size kernel is also the scalar-time bridge conditioned on its retained total whenever that total has positive probability. At $u=0,1$ only the deterministic total can be conditioned on.

The coefficient identity is exact but does not imply an efficient general algorithm. An unrestricted incidence pattern can require a large multivariate state. Useful computational regimes may include a fixed number of species, bounded separator size, or carefully chosen low-dimensional summaries; their complexity bounds require separate proofs.

For countably many batch types with $\sum_C\alpha_C\lt \infty$, there are almost surely finitely many events before $T$. Conditional on the terminal record, only finitely many factors are nontrivial, and the same construction applies. Further infinite-mean settings require their own integrability arguments.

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

Use that paper's notation. Species $i$ has threshold $`r_i`$, indicator $I_i=\mathbf 1(X_i\ge r_i)$, weight $h_i\ge0$, mean $p_i$, and variance $v_i=p_i(1-p_i)$. Let $Y=\sum_i h_i I_i$ and $V=\mathrm{Var}(Y)\gt 0$. The total species weight in each positive-rate singleton or pair is at most $W$.

Its monotone conditional switch couples $Y_i^-$ and $Y_i^+$ with the laws given $I_i=0$ and $I_i=1$. Put $D_i=Y_i^+-Y_i^-$ and $\alpha_i=h_iv_i$. Choose the upper or lower environment by an independent coin with probabilities $p_i$ and $1-p_i$; the resulting $\widehat Y_i$ has the original law before weighting by $D_i$. Define

$$
B(t)=\sum_i\alpha_i\mathrm{Cov}(D_i,\mathbf 1(\widehat Y_i\le t)),
$$

$$
J(t)=\sum_i\alpha_i\mathbb E[D_i\mathbf 1(Y_i^-\le t\lt Y_i^+)].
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
\sum_i\alpha_i\mathbb P(Y_i^-\le t\lt Y_i^+)\le\sqrt V/2.
$$

Splitting crossings according to whether $D_i$ exceeds a cutoff $l$ leads to $J(t)\le l\sqrt V/2+3WV/l$, which is weaker than the target after optimization. Moreover, the same paper proves that an absolute conditional Stein-mass fluctuation estimate fails for its direct switch, even on stars. Retaining the sign in $B$ is essential to this proposed route.

A bridge may provide a useful conditioning level for these functions or for an alternative switch. It does not automatically prove the signed bound. The revised pair paper also treats recursive vertex separators, and the revised higher-coverage paper treats private singleton clocks under a weighted bound on shared intensities and graphs of bounded neighborhood independence with comparable pair means. Those arguments give threshold-uniform results for specified classes while the displayed arbitrary-pair switching estimate remains open.

**December 3 continuation.** Retaining the signed crossing correction before taking its absolute value gives the coupling-independent quantity

```math
R(t)=B(t)+C_{\rm cross}(t)
=\mathbb E[(\mathbb EY-Y)(t-Y)_+]-VF_Y(t),
\qquad d_K\le2\|R\|_\infty/V.
```

The [signed-remainder note](signed_zero_bias_remainder.md) proves the exact identity, gives a finite-law audit checking both sides of every atom, and constructs scalar-monotone conditional transports showing that the quadratic displacement budget alone does not imply the separate optimal bounds. These transports are not coordinatewise monotone and do not refute the specified common-mark switch. Conditional on B1's moment theorem, the separate signed criterion already vanishes at its logarithmic scale; its optimal $O(W/\sqrt V)$ normalized scale remains open.

## 6. A finite-population correction for two prefixes

Index the $M$ occurrences by $e$. Write $`a_{ei}=\mathbf1_{\{i\in C_e\}}`$,
$n_i=\sum_e a_{ei}$, and $n_{ij}=\sum_e a_{ei}a_{ej}$. In particular
$n_{ii}=n_i$. Give each occurrence its own independent continuous uniform
time $U_e$. Sorting these times gives a uniform permutation of the
occurrences, independent of the ordered values. Write $H_i(k)$ for the
count of species $i$ in its first $k$ positions. This construction realizes
all fixed sizes on one space and gives $X_i(uT)=H_i(K(u))$, where
$`K(u)=\sum_e\mathbf1_{\{U_e\le u\}}`$ is independent of the *entire* rank
path $H$. In particular, it specifies the coupling between the two
experiments.

For $0\le k\le l\le M$, $M\ge2$, one has
$\mathbb E H_i(k)=kn_i/M$ and

$$
\mathrm{Cov}(H_i(k),H_j(l))
=\frac{k(M-l)}{M(M-1)}
 \left(n_{ij}-\frac{n_i n_j}{M}\right).
$$

Indeed, the same occurrence lies in both prefixes with probability $k/M$,
so its two membership indicators have covariance $k(M-l)/M^2$. By
exchangeability the covariance for two distinct occurrences is the same
for every ordered pair, and summing against all occurrences in the second
prefix gives zero because its size is fixed. The distinct-occurrence
covariance is therefore $-1/(M-1)$ times the same-occurrence covariance.
Multiplying by the incidences and summing yields the formula. All counts
are deterministic at a specified prefix when $M\le1$.

The centering term can cancel the entire clock-time variance. For example,
a species appearing in every occurrence has a binomial clock-time count
and a deterministic prefix count. Overlapping species can even have
negative prefix covariance when $n_{ij}\lt n_i n_j/M$.

## 7. Conditional process and threshold-time limits

Consider a triangular array of **deterministic terminal records**. Fix a
finite list of $d$ species. All probabilities in this section concern the
random placement of the occurrences in each row. The other species and
the sizes and overlaps of the batches are unrestricted. Write
$f_i=n_i/M$ and $c_i^2=n_i(1-f_i)$ for row-dependent quantities, and
$b(u,v)=\min(u,v)-uv$.

**Proposition 3 (uniform-time and fixed-size processes).** The following
two limits hold separately in $D([0,1],\mathbb R^d)$ with the Skorokhod
$J_1$ topology and continuous Gaussian limits.

1. If $\min_i n_i\to\infty$ and
   $n_{ij}/\sqrt{n_i n_j}\to R_{ij}$, then the centered clock-time
   counts $[X_i(uT)-u n_i]/\sqrt{n_i}$ converge to a centered Gaussian
   bridge with covariance $b(u,v)R_{ij}$.
2. If $\min_i c_i\to\infty$ and
   $(n_{ij}-n_i n_j/M)/(c_i c_j)\to S_{ij}$, then the centered
   permutation-prefix counts $[H_i(\lfloor Mu\rfloor)-u n_i]/c_i$
   converge to a centered Gaussian bridge with covariance $b(u,v)S_{ij}$.
   Their standard deviations on the original count scale are asymptotic
   to $c_i\sqrt{u(1-u)}$ at fixed interior $u$. This scale allows
   $f_i\to1$ if the number of missed occurrences also diverges.

Both limiting matrices may be singular. The conditions allow vanishing
species frequencies, since each coordinate has its own normalization.

**Proof.** For the first assertion put $w_{ei}=a_{ei}/\sqrt{n_i}$. For the
second put $w_{ei}=(a_{ei}-f_i)/c_i$. In either case consider

```math
G_i(u)=\sum_e w_{ei}\big(\mathbf1_{\{U_e\le u\}}-u\big).
```

The covariance of $G_i(u),G_j(v)$ is $b(u,v)\sum_e w_{ei}w_{ej}$.
For any fixed collection of times and any Cramér–Wold combination the
independent centered occurrence summands have maximum absolute value
tending to zero, since the number of coefficients is fixed and
$\max_{ei}|w_{ei}|\to0$. Lindeberg's theorem gives the asserted Gaussian
finite-dimensional limits, including zero-variance combinations by
Chebyshev's inequality.

For tightness each uncentered-incidence column gives an ordinary centered
uniform empirical process of sample size $n_i$, normalized by
$\sqrt{n_i}$. For the centered-incidence columns, write each coordinate
as $\sqrt{1-f_i}$ times that process on the incident occurrences minus
$\sqrt{f_i}$ times the normalized empirical process on the $M-n_i$
other occurrences. Since $c_i^2\le \min(n_i,M-n_i)$, both sample sizes
diverge in the second assertion. The one-dimensional empirical-process
theorem gives tightness with continuous limits for each term. The
coefficients are bounded, so the same holds coordinatewise and jointly
for this fixed number of coordinates. This proves process convergence
for $G$. [Donsker, *Justification and Extension of Doob's Heuristic Approach to the Kolmogorov–Smirnov Theorems*](https://www.jstor.org/stable/2236454)

For the first assertion $G$ is already the process claimed. For the second
let $Q(u)=U_{(\lfloor Mu\rfloor)}$, with $U_{(0)}=0$.
The uniform law of large numbers for the pooled empirical distribution
gives $\sup_u|Q(u)-u|\to0$ in probability, including the two endpoints.
Because the centered incidence coefficients sum to zero, one has exactly

$$
G_i(Q(u))=\frac{H_i(\lfloor Mu\rfloor)-\lfloor Mu\rfloor f_i}{c_i}.
$$

Tightness with continuous limits makes $G_i(Q(u))-G_i(u)$ uniformly
$o_P(1)$. Replacing $\lfloor Mu\rfloor f_i$ by $u n_i$ costs at most
$1/c_i$. This proves the second assertion. The same finite-dimensional
and tightness argument after adjoining the pooled empirical process
$(K(u)-Mu)/\sqrt M$ gives a jointly independent pooled bridge in the
limit, since every centered incidence column sums to zero.

**Corollary (threshold arrival times).** Let integers $1\le r_i\le n_i$
satisfy $r_i/n_i\to t_i\in(0,1)$. Write $`L_i`$ for the fractional time of
incidence number $r_i$ of species $i$ in the uniform-time experiment, or
its fractional rank (position divided by $M$) in the fixed-size experiment.
Set $s_i=\sqrt{n_i}$ in the first case and $s_i=c_i$ in the second. Under
the corresponding hypotheses of Proposition 3,

$$
\left(\frac{n_i}{s_i}\left[L_i-\frac{r_i}{n_i}\right]\right)_{i=1}^d
\ \Rightarrow\ (-Z_i(t_i))_{i=1}^d ,
$$

where $Z$ is the corresponding Gaussian bridge. Thus the cross covariance
of the limit is $b(t_i,t_j)R_{ij}$ or $b(t_i,t_j)S_{ij}$, respectively.

**Proof.** Let $`G_i^*`$ denote the centered, scaled process in the
appropriate assertion. The count at $`L_i`$ equals exactly $`r_i`$, since
occurrences have distinct times or distinct ranks and hit each species at
most once. Hence $`(n_i/s_i)(L_i-r_i/n_i)=-G_i^*(L_i)`$. Tightness makes
the right side bounded in probability, and $s_i/n_i\to0$ gives
$L_i\to t_i$ in probability. Asymptotic equicontinuity then gives
$`G_i^*(L_i)-G_i^*(t_i)=o_P(1)`$ jointly. This also applies to any fixed
finite list of thresholds per species by repeating coordinates.

The uniform empirical-process theorem supplies the clock-time limit. For
a single centered incidence column the fixed-size limit is also a case
of Rosén's finite-population invariance principle (Theorem 13.1 with
sampling fraction one): its standardized entries have squared sum one
and their largest magnitude tends to zero. The direct argument above
identifies the full cross-species Gram matrix for different thresholds.
[Rosén, *Limit theorems for sampling from finite populations*](https://doi.org/10.1007/BF02591138)

On deterministic pair records with independent uniform event times, the bounded local-score theorem in the pair manuscript also gives its scalar threshold-uniform rate using the actual **conditional** variance. Its joint corollary treats a fixed vector of aggregate threshold scores on growing sets of species. It requires diverging marginal variance relative to squared batch weight and convergence of the normalized covariance matrix. Conditioning on a prescribed retained total requires separate analysis. [Joint pair-score corollary](../papers/pair_indicator_coupling.tex)

These applications of classical process limits add joint conditional threshold-time and
permutation-prefix limits to the repository. They address a different
regime from a Gaussian approximation to a sum over a growing set of
species, or to a fresh iid sample with random terminal incidence. In
particular, removing the pooled bridge at the process level does not bound
the Kolmogorov distance of the fixed-sample discovery statistic.

## 8. Additional arrivals and the conditioning field

For a batch clock of positive rate $\alpha_C$, let $S_C$ be the time of
its arrival of rank $m_C$ for a fixed integer $m_C\ge1$. Conditional on
$S_C=s$, the $m_C-1$ earlier times are uniform order statistics on
$(0,s)$, there is one event at $`s`$, and the post-$`s`$ process is a fresh
Poisson process. This follows from the constant ordered density before
the terminal arrival and independent subsequent exponential interarrivals.
Consequently at deterministic $t\ge0$, writing $x_C=\prod_{i\in C}z_i$
and $v=\min(t/s,1)$, the conditional PGF contribution is

```math
(1-v+v x_C)^{m_C-1}
\,x_C^{\mathbf1_{\{s\le t\}}}
\exp\{\alpha_C(t-s)_+(x_C-1)\}.
```

For finitely many independent batch clocks these factors multiply after
conditioning on their own endpoints. The endpoint atom matters. For the
first arrival of a single clock, the count at half that arrival time is
zero with probability one. Conditioning on one occurrence by a fixed
horizon instead gives a Bernoulli count of mean one half at half the
horizon. Likewise the Gamma waiting times for two species supported by a
single shared batch are identical at equal thresholds.

Guetz's matching lemma conditions on second arrivals of independent clocks
and ordered first times. For a fixed third arrival the earlier *pair* of
times has a constant ordered density, but integrating out the middle time
weights the first time $t$ by $s-t$. For endpoints $(4,3)$ and ordered
first times $(1,2)$ the two assignment weights are $3$ and $4$.
A geometric number of extra arrivals with independent acceptance can
recover exponential auxiliary deadlines when the rejected times and the
number of trials remain hidden. Revealing a fixed number of such trials
instead yields a Gamma waiting time conditional on that number. These
identities describe batch-level randomness available after the stated
conditioning. A switch on the incident species still requires control of
its joint displacement and signed threshold crossings.
[Guetz, matching with deadlines](https://learnedresponselabs.github.io/sources/papers/luce_cycles_temperature_path/main.tex) · [Clock augmentation and Gamma races, Sections 1–2](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_augmentation_and_gamma_races.md)

## 9. Exact finite implementation and continuation

The [incidence verifier](../scripts/verify_incidence_bridges.py) accepts a
table of integer multiplicities keyed by incidence sets. Its exact
methods return a probability dictionary keyed by counts or by cumulative
count paths on a strictly increasing rational grid through $1$. A
statistic can be applied using the dictionary pushforward.

~~~python
from fractions import Fraction
from scripts.verify_incidence_bridges import IncidenceKernel, pushforward

kernel = IncidenceKernel(3, {(0, 1): 2, (1, 2): 1})
two_retained = kernel.fixed_law(2)
at_half = pushforward(kernel.grid_law([Fraction(1, 2), 1]),
                      lambda path: path[0])
~~~

The grouped grid method enumerates the weak compositions of each type
count $`m_C`$ into $q$ intervals and accumulates equal partial paths.
Its work at that type is at most $O(dq L\binom{m_C+q-1}{q-1})$ arithmetic
operations for $L$ incoming paths, treating an exact arithmetic operation
as a unit and with binomial coefficients and powers precomputed. For
fixed-size deletion it keeps a total-degree coordinate and accumulates
the binomial coefficients. A stage with $L$ states costs
$O((d+1)L(1+\min(k,m_C)))$ arithmetic operations given the binomial
coefficients. Memory scales with the number and dimension of partial
states. These state spaces and the bit lengths of rational coefficients
can grow substantially. For larger tables, the grid sampler assigns a
single interval to each indexed occurrence using an integer draw with a
common denominator. The fixed-size sampler draws without replacement
from the multiplicity table. Both accept an explicitly supplied
standard-library random generator. They return individual draws.

The [machine-readable report](../reports/incidence_bridge_verification.json)
compares every grid and fixed-size coefficient with independent indexed
enumeration on its stated records. It checks both temporal and prefix
means and covariances, scalar-time marginals, binomial mixing, the joint
threshold-bin law under an independent rank permutation and pooled time change, repeated
types, overlapping hyperedges and the two-record insufficiency example.
The examples include rational grids near both endpoints and unequal
threshold weights. The record-conditional bridge laws have no rate parameter. A separate
test exercises the common-list endpoint marks in the neighborhood theorem
of the revised higher-coverage paper. It uses a five-vertex clique,
threshold one, integer multiples of $\log 2$ for the intensities, and a
unit-modulus tilt with rational real and imaginary parts. Exact rational
inclusion–exclusion checks the mark-support law at nine totals, both with
all four incident edges free and with two pinned. A second check covers
induced neighborhoods in a bipartite line graph, including unequal
clique sizes and three rate scales. Finite
coefficient checks and sampler support checks establish no convergence
rate. For a next quantitative problem, bound the error of the threshold
rank approximation on a fixed projection with nearly singular centered
incidence Gram matrix. A scalar anti-concentration estimate for the
weighted aggregate over growing projections would be a further, distinct
step.

