# Distinct covering systems with moduli one less than a prime

**[Peilin Liu](https://github.com/peilinliu66-dev)**  
AI-assisted research and writing  
30 December 2026

**Proposed theorem (Erdős problem 273).** There is no finite covering of the integers by residue classes with pairwise distinct moduli of the form $p-1$, where $p$ is a prime and $p\ge 5$.

**Status.** On 30 December 2026 at 14:00 UTC, the finite search tree closed for the first time in this project. A traversal from all 303 roots found 1,187,339 terminal prefixes and no uncovered branch. The local bounds were checked during construction. A later rerun was stopped before completion. The argument and computations have yet to be independently verified. Section 7 distinguishes the coverage of the search tree from the arithmetic checks required for the theorem.

**Abstract.** We reduce the question to 303 minimal sets of uncovered residues modulo 144. At each subsequent node we retain only certain projected residues, allowing the first digit at a small prime to vary from one base point to another. This relaxation makes the passage between a node and its children reversible. We construct probability measures on the remaining boxes and bound the probability of coverage by exposing prime coordinates in succession. Supermodularity permits the use of nested comparison events. A two-coordinate decomposition retains the common residue of a modulus modulo 6 across different rank configurations. We describe how the resulting inequalities are certified and how the contribution of arbitrarily large primes is bounded. The linked technical appendices give further details of the computations.

## 1. The question and the reduction

Erdős and Graham ask on [p. 24 of their book](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf#page=20) whether one can choose finitely many distinct primes $p_i\ge5$ and one residue class for each so that

$$
\mathbb Z=\bigcup_i\bigl(a_i+(p_i-1)\mathbb Z\bigr).
$$

Call a modulus $m$ *admissible* if $m+1$ is a prime at least 5. Each modulus may occur at most once. Since every admissible modulus is even, one could equivalently ask for two covers of $\mathbb Z$ using disjoint sets of moduli $k\ge2$ with $2k+1$ prime, one for each parity. Throughout we use the original moduli $m=2k$.

Suppose a finite cover exists. We may add one class for each member of any finite set of missing admissible moduli. All arguments about the cover take place modulo a common multiple of the moduli in the cover and the auxiliary moduli used in the argument. In particular, only finite probability spaces are needed for the cover itself. Infinite sums provide bounds uniform in the common multiple.

### 1.1. Uncovered residues modulo 144

The admissible divisors of $144=2^4 3^2$ are precisely

$$
4,\ 6,\ 12,\ 16,\ 18,\ 36,\ 72.
$$

Place these seven classes first. Within either parity $s$ use the coordinates

$$
i=(x-s)/2\bmod8,\qquad j=x\bmod9.
$$

Read the digits from least to most significant. In each parity we may independently permute sibling subtrees in the binary and ternary digit trees. We may also interchange the two parities. Extend these operations by keeping the higher digits and all other prime coordinates unchanged and applying the Chinese remainder theorem. Every class of even modulus lies in a single parity, and its restrictions in the two trees are prefixes. Its image is therefore a single class of the same modulus.

Write $E$ for the set of uncovered residues. If an allowed transformation $g$ sends $E$ into $E'$, any cover of $E'$ by the remaining moduli pulls back to a cover of $E$. Moreover, for any class $C$ of the next modulus we have

$$
g(E\setminus g^{-1}C)\subseteq E'\setminus C.
$$

Thus at every step it suffices to retain the minimal uncovered sets up to the allowed transformations. Adding the seven moduli in the displayed order gives successively

$$
1,\ 2,\ 3,\ 7,\ 17,\ 46,\ 303
$$

minimal orbits. The enumeration tries every residue of each new modulus. For each binary tree permutation, it first tests the matching of the three leaves within a branch modulo 3, with edges given by inclusion, and then the matching of the three branches. Each test has only three vertices on each side, so all Hall inequalities can be checked directly. See the [root lemma](E273-起点.md) and [enumerator](heads273.cpp). For each retained set we may choose any realization by seven classes, since the remaining task depends only on $E$.

### 1.2. Keeping only projections

Put $N=144\cdot5\cdot7\cdot11=55440$ and $d_m=\gcd(m,144)$. The complete list of admissible moduli with $m/d_m\in\{5,7,11\}$, in the order used below, is

$$
S=(10,22,28,30,40,42,60,66,88,112,126,180,198,240,336,396,1008).
$$

A node consists of a root and a projected residue $a_m\bmod d_m$ for each modulus in a prefix $S_0$ of $S$. For $t\in E$ and $j\in\{5,7,11\}$ put

$$
R_j(t)=j-\#\{m\in S_0:m/d_m=j,\ t\equiv a_m\pmod{d_m}\}.
$$

Discard a base point $t$ if any of its widths is nonpositive. At a retained base point, each class already processed removes at most one first digit on its corresponding axis. Thus the remainder contains a product box with side lengths $R_5,R_7,R_{11}$ in the three sets of first digits. We may shrink to these exact lengths as necessary. Take $R_2=2$ and $R_3=3$, so that the fifth binary digit and third ternary digit are the first digits of their respective remaining coordinates.

**Relaxation of the digits.** For every unprocessed $m\in S$, retain a single global projection $a_m\bmod d_m$. At each base point satisfying that projection, allow the label to choose its own digit modulo $j=m/d_m$. All other moduli retain a single ordinary residue class each. The assertion $Q(v)$ at a node $v$ is that, for **every** choice of boxes of the prescribed widths at the individual base points, the remaining labels cannot cover their union, even with this relaxation. The original problem is included by taking the digit of each modulus constant across base points.

**Projection lemma.** In the relaxed model, once the projection of the next label is fixed, a cover exists at the parent if and only if a cover exists at the corresponding child.

*Proof.* Given a cover at the parent, remove the digit selected at each base point hit by the projection. If the digit is outside the box, remove an arbitrary digit on that axis instead. The other labels cover the resulting child boxes.

Conversely, start with any covered family of child boxes. At each affected base point add one missing digit on axis $j$ and assign that digit to the new label. If the point disappeared at this step, its parent width on axis $j$ was 1. Choose any singleton there and any sets of the prescribed sizes on the other axes. Leave unaffected points unchanged. The new label covers every part added back. This direction uses the freedom to choose digits separately at different points. $\square$

By iteration, an exclusion at the parent restricted to a specified set of projection suffixes proves $Q$ for each corresponding descendant. In Section 3 the only property of an unprocessed $m\in S$ used at a given $t$ is that it occupies at most one digit. Its projection $a_m\bmod d_m$ is common to all base points. The estimates therefore apply in the relaxed model. A test establishing only impossibility for ordinary global residue classes can stop the path of a hypothetical original cover, but does not by itself justify transferring $Q$ to another node.

When generating children we need only one representative of each orbit under the stabilizer of the fixed prefix. Compare a new address $a\bmod d$ with old addresses $b\bmod e$ of the same parity. The exponents of 2 and 3 in $\gcd(d,e,a-b)$ give their common prefix lengths, with the parity digit counted in the binary length. If two candidates of the same parity give identical lengths against every old address, then in each tree the two sibling subtrees where they first diverge contain no deeper address that must be fixed. Interchange the subtrees and align the remaining digits. This works independently on both axes. A projection missing the original uncovered set altogether can be moved to any projection meeting it.

If two nodes have the same unprocessed moduli, one may also transform the boxes of the first by tree permutations and shrink them pointwise to boxes of the second. In that case $Q$ for the second implies $Q$ for the first. This inference requires an established exclusion at the target. See [inclusion of residual boxes](E273-余数盒之间的包含.md) and the [reduction appendix](E273-归约技术附录.md), which also gives an [independent enumeration](check_reduction273.py) of the 303 roots.

## 2. Exposing coordinates and comparing ranks

Call each remaining class or relaxed item a *label*. As we reveal prime coordinates, a label is *active* if all its restrictions on the revealed coordinates hold. We charge it at the last coordinate it restricts. Let $L_j$ be the event that some explicit label charged at low axis $j$ hits the sampled point. Let $L_*$ be the event of a hit by an unlisted smooth modulus, and $H_q$ the event of a hit by a label with largest prime factor $q\ge13$. Under a cover, every probability measure supported on the boxes satisfies

$$
1\le\Pr\left(\bigcup_j L_j\right)+\Pr(L_*)+\sum_{q\ge13}\Pr(H_q).
$$

It therefore suffices to construct a measure for which the right side is strictly less than 1. The measure may depend on the entire actual placement. We may initially bound the first term by $\sum_j\Pr(L_j)$. When taking account of overlaps, only the probability of the union needs to be bounded.

### 2.1. A single step

Under the current conditional uniform measure on one axis, let $s$ be the sum of upper bounds on the individual proportions of the active labels charged at this step. Their union has actual proportion $\alpha\le\min(1,s)$. Fix $\gamma\ge1$. Place as much mass as possible outside the union subject to a density bound $\gamma$. The resulting probability of a hit is

$$
(1-\gamma(1-\alpha))_+\le (1+\gamma(s-1))_+,
\qquad x_+=\max(x,0).
$$

Indeed, the complement can carry at most $\gamma(1-\alpha)$, and the union can carry any remaining mass. For later labels the conditional probability of any event on this axis is at most $\gamma$ times its uniform probability. Points already hit still participate in all subsequent steps. Earlier and later hits may overlap.

### 2.2. Marginals and supermodularity

Let $F$ be a nondecreasing supermodular set function on finitely many labels with $F(\varnothing)=0$. Supermodularity means that the increment from adjoining a given new label is nondecreasing in the set already present. Suppose $A$ is a random subset with $\Pr(i\in A)\le q_i\le1$. Order the labels by decreasing $q_i$ and let $P_i$ denote the set of predecessors of $i$. Inserting the elements of $A$ in this order gives

$$
F(A)\le\sum_{i\in A}\bigl[F(P_i\cup\{i\})-F(P_i)\bigr].
$$

The increments are nonnegative. Taking expectations and telescoping yields

$$
\mathbb E F(A)\le\int_0^1 F(\{i:q_i\ge u\})\,du. \tag{1}
$$

No independence is required. The positive part of a sum of nonnegative weights minus a constant is nondecreasing and supermodular as a function of the selected labels. Restriction to a fixed subset and nonnegative weighted averaging preserve both properties. Applying (1) backwards from the last axis, we may thus bound the survival events on each axis by fully nested events with the prescribed marginal bounds.

For $j\in\{2,3,5,7,11\}$ put $e_j(m)=v_j(m/d_m)$. If $e_j>0$, the proportion in the box is at most $j^{1-e_j}/R_j$. For fixed caps $1\le\gamma_j\le R_j$ at a base point, use independent reference ranks with

$$
\Pr(K_j\ge k)=\gamma_j j^{1-k}/R_j,\qquad k\ge1.
$$

A label with $e_j=0$ always survives this axis. On a high axis $p\ge13$ the corresponding formula is $\Pr(K_p\ge k)=\gamma_p p^{-k}$, where $1\le\gamma_p\le p$. Independence belongs to the reference ranks. For caps depending on the active set, Section 4 replaces the independent ranks on that range by a recursion.

### 2.3. Combining tests

Each base point may have its own order of axes, density caps and insertion order for marginal estimates. For a fixed placement, each strategy must incur a charge of at least 1 under a cover. Give the strategies nonnegative weights $w_\sigma$ of total weight $T>0$. The resulting charge must be at least $T$. We may therefore add the charges of different strategies for a common address before maximizing over that address. A common upper bound strictly below $T$ excludes every placement. All strict comparisons below are made after converting the weights to integers.

## 3. Moduli with largest prime factor at most 11

We first describe the five-axis test used on the difficult branches. At each base point $t$, expose the five low axes in a specified order. Assign each unprocessed 11-smooth modulus to the last axis it restricts. A modulus $m$ can be active at $t$ only if $t\equiv a_m\pmod{d_m}$.

### 3.1. Positive ranks and higher digits

Consider the charge at axis $j$. For every earlier low axis $p$ let $z_p=\mathbf 1_{\{K_p\ge1\}}$, whose success probability is $\gamma_p/R_p$. Conditional on these indicators, drop every label encountering a zero rank on a required earlier axis. For a remaining label $i$, the joint probability of satisfying its higher-power conditions on the earlier axes is

$$
q_i=\prod_{\substack{p\text{ precedes }j\\e_p(i)>1}}p^{1-e_p(i)}.
$$

Indeed, the conditional tail given a positive rank is $p^{1-k}$, and the reference ranks are independent. With the indicators fixed, apply (1) to the positive-part function of Section 2.1 using a single $u$, retaining precisely the labels with $q_i\ge u$. The integral has only finitely many breakpoints $q_i$.

Group together moduli restricting only the same axis $j$ and having the same $d_m$. The total width of such a group $g$ is

$$
U_g=\sum_{m\in g}j^{1-e_j(m)}.
$$

Any modulus whose identity must be retained can be listed separately. The members of a group may have different projected addresses. Sample one address with probability proportional to the width at that address, using the same draw at every base point and for every strategy. The expected hit indicator is the fraction of the original width whose projections hit that point. By convexity of the positive part, Jensen's inequality applied term by term reduces the problem to bounding the total charge for deterministic choices of the sampled addresses. This argument permits arbitrary placements within each original group.

### 3.2. Enforcing common addresses

Incorporate the base point, strategy, positive-rank pattern and quantile interval into the weights. Let $x_i$ indicate whether the projected address of an eligible label hits this base point. The local expression to be bounded is

$$
\left(\sum_i b_i x_i-\theta\right)_+.
$$

After removing the common factor, $\theta=\gamma_j-1$. The coefficients are $b_i=\gamma_j j^{1-e_j(i)}/R_j$ for individual labels and $b_g=\gamma_j U_g/R_j$ for one-axis groups. In any chosen order put

$$
d_i^*=\min\left\{b_i,\left(\theta-\sum_{k<i}b_k\right)_+\right\},
\qquad a_i^*=b_i-d_i^*.
$$

Choose a nonnegative matrix $(p_{ij})$ with zero diagonal, row sums at most $d_i^*$ and column sums at most $a_j^*$. Then

$$
\left(\sum_i b_i x_i-\theta\right)_+
\le\sum_j\left(a_j^*-\sum_i p_{ij}\right)x_j
+\sum_{i,j}p_{ij}x_ix_j. \tag{2}
$$

The right side is nonnegative, and subtracting the expression inside the positive part from it gives exactly

$$
\theta-\sum_i d_i^*+
\sum_i(1-x_i)\left(d_i^*-\sum_jp_{ij}x_j\right)\ge0.
$$

Taking $p_{ij}=0$ recovers the usual bound by successive increments. Summing the local inequalities yields linear charges $A_{i,v}$ for item $i$ at address $v$ and directed quadratic charges $C_{i,v,j,w}$ for a pair. A uniform bound over all addresses is

$$
\sum_i\max_v\left(A_{i,v}+\sum_{j\ne i}\max_w C_{i,v,j,w}\right).
$$

The same projected address must be used at every base point. Enforcing more of this consistency can reduce the bound. First, once some addresses are fixed, a known difference $\max_w C_{i,v,j,w}-C_{i,v,j,a_j}$ can be subtracted from a quadratic charge. Second, when a single-axis label has already incurred a charge, one can reduce the mass to be charged later. We use the latter correction only for the 11-smooth union, leaving the reference ranks for the high primes unchanged. See [matching between labels](lowgain/E273-跨项匹配.md), [the complement bound](lowgain/E273-多纯组补集.md), [directed quadratic differences](lowgain/E273-锚定地址的二次差额.md) and [joint activation](lowgain/E273-联合触发的递推扣减.md). Where several upper bounds apply to the same charge, we take their minimum.

When a forest is used to retain common assignments of several labels, the same allocation from a local positive part cannot be used twice. Every further deduction must first subtract the capacity already used and be proved on the remainder. See [pairwise charging](E273-低段成对计价.md) and [the integer tables](E273-共享整数表.md) for feasible allocations and variants that take only the larger of two deductions.

Dot's H09 work suggested the use of a forest for overlap deductions and the avoidance of prescribed cells with fixed marginals. The [overlap argument](E273-相交扣减.md) adapts the former to successive conditional distributions. The [coupling of the last two axes](E273-末两轴联合取权.md) uses the latter idea. These arguments require their own bounds on the joint density and the reference rank probabilities when the coupled strategy is used. The other five-axis strategies retain the formulas above. No unverified search outcome from the preliminary experiments is assumed here.

The [technical appendix on low-prime matching](lowgain/E273-低段匹配技术附录.md) specifies how each deduction applies to the probability of the union, and how to bound an entire subtree when the internal search is stopped early.

### 3.3. Smooth moduli outside the explicit list

For labels outside the local positive parts we may use a union bound by multiplying the conditional probability bounds on all restricted axes. Enumerate the moduli $m\le10^{10}$ individually. For larger even 11-smooth numbers drop the primality requirement on $m+1$. With $P^+(m)$ denoting the largest prime factor, set

$$
B=\prod_{p\in\{3,5,7,11\}}\frac{p}{p-1}
-\sum_{\substack{m\le10^{10},\ 2\mid m\\P^+(m)\le11}}\frac1m.
$$

The first term uses $\sum_{k\ge1}2^{-k}=1$. Relative to the uniform measure on the common period, concentration at $t$ followed by the axis density bounds gives the following bound on the density of the weighted sum of the strategy measures in the ordinary five-axis test.

$$
6N\max_t\sum_{\sigma\text{ based at }t}w_\sigma
\prod_{j\in\{2,3,5,7,11\}}\frac{\gamma_{\sigma,j}}{R_j(t)}.
$$

Here $6N=144\prod_{j\in\{2,3,5,7,11\}}j$. Multiplying this bound by $B$ accounts for the entire smooth tail. In a coupled strategy the corresponding joint density factor must also be included. See [checkpolicy273.py](graphs/checkpolicy273.py) and [intlow273.py](graphs/intlow273.py).

Another family of tests first enlarges the regions occupied by a few one-axis groups and then reweights the remaining boxes. A residual width may then be less than 1. The reference tail probabilities must be capped at 1, and the preceding formulas conditional on positive ranks require modification. For the appropriate normalization and convexity arguments see [Sections 2–4 of the box test](graphs/E273_通用盒.md), [product weights](graphs/E273_乘积权细化.md) and [conditional ranks](E273-条件秩与单轴放宽.md).

## 4. The high-prime charge is nondecreasing and supermodular

Charge the moduli with largest prime factor $q\ge13$ in increasing order of $q$. Once the five low axes are fixed, only the set of active labels matters. Fix $0\le\delta_q<1$ and $\gamma_q=(1-\delta_q)^{-1}\le q$. If $A$ is the set of active moduli due at this step, put

$$
s=\sum_{m\in A}q^{-v_q(m)},\qquad h(s)=\gamma_q(s-\delta_q)_+.
$$

By Section 2 the charge at this step with a fixed density cap is at most $h(s)$. Use reference ranks for the subsequent steps. Backward induction then gives a nondecreasing supermodular function of the active labels at the end of the low axes.

### 4.1. Adaptive caps for the early primes

For $13\le q\le101$ we may reduce the actual density cap to $g(s)=(1-\min(s,\delta_q))^{-1}$. If $s<\delta_q$, avoid all hits at this step. Otherwise retain the original rule. When estimating the later contribution from $q\ge103$, the original caps on the early primes remain valid.

Work backwards over the early primes alone, with zero continuation charge at the end. Write $B$ for the active labels due later and $F$ for the continuation function. Put

$$
B_k=\{m\in B:v_q(m)\le k\},\qquad F_k=F(B_k),\qquad
L=\sum_{k\ge1}\frac{q-1}{q^{k+1}}(F_k-F_0).
$$

By (1) the current and subsequent charges together are at most $h(s)+F_0+g(s)L$. To retain supermodularity in the backward induction, use the upper bound $F_0+J(s,L)$, where

$$
J(s,L)=
\begin{cases}
L/(1-s),&s<\delta_q,\quad L\le1-s,\\
\gamma_q(L+s-\delta_q),&\text{otherwise}.
\end{cases}
$$

For $s<\delta_q$ this is the larger of the two displayed expressions, so it is indeed an upper bound.

First, $L$ is nondecreasing in $B$. When adding a label that also belongs to $B_0$, the inclusion $B_0\subseteq B_k$ and supermodularity show that the increment of $F_k$ is at least that of $F_0$. For the other labels monotonicity suffices. For each $0\le a\le q$ the function

$$
F_0+aL=(1-a/q)F_0+\sum_{k\ge1}a(q-1)q^{-k-1}F_k
$$

is nondecreasing and supermodular.

Next, $J$ is nondecreasing and convex in each variable separately, with increasing differences. In the first region the two partial derivatives $L/(1-s)^2$ and $1/(1-s)$ are at most $\gamma_q$. Across the boundary the function is continuous and both slopes become $\gamma_q$. Thus the mixed difference for two current labels, or one current and one future label, is nonnegative.

For two nested sets of future labels, consider adding the same new label to each. The two endpoints of the resulting interval of $L$ values are both nondecreasing as the starting set increases. Let $a$ be the secant slope in $L$ for the smaller set, using the right derivative on a degenerate interval. The slope for the larger set is at least $a$, and $0\le a\le q$. Comparing the two increments therefore reduces to supermodularity of $F_0+aL$. The same formula gives monotonicity. This proves the induction step.

### 4.2. A common comparison distribution for all address subsets

To keep a label's address fixed across rank configurations, evaluate the following quantity on an enlarged pool of labels.

$$
\kappa=
\begin{cases}
(J(s,L)-h(s))/L,&L>0,\\
g(s),&L=0.
\end{cases}
$$

The function $J(s,L)-h(s)$ is convex in $L$, vanishes at $L=0$ and is nondecreasing in $s$. Its slopes in $L$ lie between $g(s)$ and $\gamma_q$, so $g(s)\le\kappa\le\gamma_q$. Any subset has $s'\le s$ and $L'\le L$, whence

$$
J(s',L')\le h(s')+\kappa L'.
$$

Equality holds for the enlarged pool. At each common rank history all subsets can therefore use the distribution

$$
\pi_q(0)=1-\kappa/q,\qquad
\pi_q(k)=\kappa(q-1)q^{-k-1}\quad(k\ge1).
$$

Expanding step by step bounds the early charge of a subset by the expected sum of its $h(s')$ terms. For the enlarged pool this expectation equals the recursive value. We use this common distribution only to estimate charges after fixing the low ranks. The supermodularity needed for the low axes is proved first for the recursion of Section 4.1.

The idea of adaptive density bounds appears in [Dai, H. Li, J. Li and Yi, Section 3](https://arxiv.org/pdf/2611.15110#page=16). Here the boundary $L=1-s$ varies with $s$. See [adaptive distortion](E273-自适应失真.md), [adaptive matching](E273-自适应匹配.md) and [common transitions for six residues](E273-早段共用自适应转移.md) for the recursion, arithmetic truncation and rounding.

## 5. Retaining common residues modulo 6

We first describe an optional adjustment of the weights. Fix $t$ and let $H_t(U)$ be the conditional upper bound for the high-prime charge when $U$ is exactly the set of low axes with positive ranks. Even for patterns of zero probability, define the function using the independent conditional geometric tails. Here we consider the five-axis tests of Section 3 with widths at least 1.

With all further digits of the ranks fixed, each label is visible precisely when $U$ contains a particular fixed subset of axes. Thus the set $A(U)$ of visible labels satisfies

$$
A(U\cap V)=A(U)\cap A(V),\qquad
A(U\cup V)\supseteq A(U)\cup A(V).
$$

By Section 4, $H_t$ is itself nondecreasing and supermodular, and conditional averaging preserves these properties. We can therefore add arbitrary nonnegative multiples of the following vectors to the coefficients indexed by $U$.

$$
e_{U\cup\{i\}}-e_U,\qquad
e_{U\cup\{i,j\}}+e_U-e_{U\cup\{i\}}-e_{U\cup\{j\}},
$$

where $i,j\notin U$, $i\ne j$, and $e_V$ is the coordinate unit vector. Each adjustment can only increase the upper bound or leave it unchanged. Finally replace negative coefficients by zero. This is the role of `shifts` in [intlow273.py](graphs/intlow273.py) and `shapemoves` in [verifyflex273.py](graphs/verifyflex273.py). The weighted masses below are these adjusted nonnegative coefficients. They need no renormalization and do not change $T$ in Section 2.3.

### 5.1. A decomposition into cylinders on two axes

Fix the other ranks. Let $F$ be any nonnegative, nondecreasing supermodular charge from Section 4 on a finite set of active labels, with $F(\varnothing)=0$. Label $i$ has a binary cylinder $C_i$ and a ternary cylinder $D_i$ of depths $a_i\ge1$ and $b_i\ge0$, respectively. A cylinder of depth $a$ on the $p$-axis specifies the $a$ least significant digits, that is, one residue class modulo $p^a$.

Fix a parity. At positive ternary depth retain the first digit $v\bmod3$. Depth-zero labels are shared among the three possible first digits. Set

$$
V_v(a,b)=F\bigl(\{i:a_i\le a,\ b_i\le b,\ 
      (b_i=0\ \text{or}\ D_i\subseteq v+3\mathbb Z)\}\bigr).
$$

Both depth restrictions apply to both kinds of labels. Take $V_v(0,b)=V_v(a,-1)=0$ and let $\Delta_2,\Delta_3$ be the first backward differences in the respective depths.

**Cylinder decomposition lemma.** The pointwise value $F(\{i:x\in C_i,\ y\in D_i\})$ is bounded above by a nonnegative weighted sum of indicators of product cylinders. At each depth pair $(a,b)$ and in each first-digit group, the sum of the weights is at most $\Delta_2\Delta_3 V_v(a,b)$. The budget at $b=0$ is counted only once.

*Proof.* Choose two total orders, one by nondecreasing binary depth and the other by nondecreasing ternary depth. In the binary order let $P_i$ consist of all predecessors of $i$ and $A_i$ of those predecessors $j$ satisfying $C_i\subseteq C_j$. In the ternary order let $T_\ell$ consist of the predecessors of $\ell$ of depth zero or with the same ternary first digit as $\ell$. Put

$$
c_\ell(X)=\mathbf1_{\{\ell\in X\}}
\bigl[F((T_\ell\cap X)\cup\{\ell\})-F(T_\ell\cap X)\bigr].
$$

This is nonnegative and nondecreasing. Initially assign to $C_i\times D_\ell$ the weight

$$
\tau_{i\ell}=c_\ell(A_i\cup\{i\})-c_\ell(A_i).
$$

Fix $x,\ell$ and sum over the $C_i$ containing $x$. Intersecting binary cylinders are nested, so the sum telescopes in the binary order to $c_\ell(\{i:x\in C_i\})$. Sum next over the $D_\ell$ containing $y$. All the actual ternary predecessors are in $T_\ell$. Supermodularity gives the required pointwise upper bound.

Write $X_{v,b}$ for the members of $X$ of ternary depth at most $b$ compatible with $v$. Let

$$
G_{i,v}(b)=F((P_i\cup\{i\})_{v,b})-F((P_i)_{v,b}).
$$

For fixed $i,v$, the sum of the corresponding $\tau_{i\ell}$ through depth $b$ telescopes in ternary order to the expression for $G_{i,v}(b)$ with $A_i$ in place of $P_i$. It is therefore at most $G_{i,v}(b)$. Supermodularity gives $G_{i,v}(b)\ge0$ and shows that it is nondecreasing in $b$.

First allocate $G_{i,v}(0)$ on the entire ternary space. This quantity is independent of $v$. After meeting the depth-zero demand, the unused weight is available on every first-digit branch, since each point belongs to only one branch. Proceed in order of increasing depth. Meet each demand first from unused weight, then from increments of the budget at depths no greater than that demand's depth. The cumulative bound at each depth guarantees sufficient weight. Whenever weight from depth $j$ is used, enlarge the corresponding cylinder to its depth-$j$ ancestor, preserving pointwise domination. Finally, telescoping in binary order gives

$$
\sum_{i:a_i=a} G_{i,v}(b)=\Delta_2 V_v(a,b).
$$

Taking the ternary difference proves the claim. $\square$

Only second-order supermodularity is used. See [crossed addresses](E273-交叉地址.md) for a more general version retaining two coarse addresses simultaneously.

### 5.2. Reduction to 160 cells

For a five-axis strategy at $t$, realize $K_2,K_3$ as the numbers of consecutive zero digits beyond the digits specified modulo 144. In the aligned comparison, a deeper class requires those extra digits to be zero. Each base point retains its actual four low binary digits and two low ternary digits. Write $h$ for the three positive-rank indicators on axes $5,7,11$. Conditional on $h$, the laws of the higher tails on those axes are independent of the base point and strategy. Thus a common cylinder decomposition applies.

Index the cells by

$$
c=(a,b,h),\qquad 1\le a\le5,\quad 0\le b\le3,\quad h\in\{0,1\}^3.
$$

At $t$ let $m_c(t)$ be the weighted mass with the three indicators equal to $h$, requiring in addition $K_2>0$ when $a=5$ and $K_3>0$ when $b=3$. Both requirements can occur together. A cylinder enlarged to an ancestor still prescribes one branch at each remaining digit beyond the base point and the first-digit conditions. The same conditional geometric bound therefore applies. For a cylinder of depths $A,B$ with $a=\min(A,5)$ and $b=\min(B,3)$, the fraction of this mass it can occupy is at most $2^{a-A}3^{b-B}$. Multiplying the depth differences by this factor and summing amounts to averaging over the subsequent independent geometric tails at either cutoff. This leaves $5\cdot4\cdot8=160$ cells. Explicitly, if $\Pr(J\ge k)=p^{-k}$, then

$$
\sum_{k\ge0}p^{-k}\bigl(f(A+k)-f(A+k-1)\bigr)
=\mathbb E f(A+J)-f(A-1).
$$

For a finite family of moduli the functions involved are eventually constant.

Put $D=2^{\min(a,4)}3^{\min(b,2)}$ and let $r$ be a coarse residue modulo $\gcd(D,6)$. A bound for the weighted mass of the relevant cylinder is

$$
B_{r,c}=\max_{\substack{u\bmod D\\u\equiv r\pmod{\gcd(D,6)}}}
\sum_{t\equiv u\pmod D}m_c(t).
$$

The cylinder decomposition multiplies $B_{r,c}$ by a nonnegative mixed difference, so we may increase $B$ at this stage. Before using signed coefficients we complete the enlarged pool of labels and use one common charge function at all endpoints. A separate upper bound for an endpoint cannot be multiplied by a negative coefficient. Summation by parts in the two depth variables transfers the differences to $B$ and gives coefficients of aligned charges for each coarse residue. On passing from $b=1$ to $b=0$, the three ternary first digits merge into one parity. For signed coefficients we may add nonnegative combinations of the monotonicity and supermodularity inequalities for the aligned charges, or raise negative coefficients to zero. Finally choose a nonnegative integer matrix $W_{c,r}$ with six columns. Pay any positive excess of the required coefficient over $W$ using the corresponding full-cell upper bound. See [verifysix273.py](graphs/verifysix273.py).

### 5.3. Shared and local first digits

Fix a cell and suppress its index. Let $B$ be the active labels whose moduli are coprime to 3, and $C$ the others. Each member of $B$ is assigned to one parity and each member of $C$ to one residue modulo 6. Write $B_s,C_r$ for these actual assignments and put

$$
P=\max_{s=0,1}\sum_{r\equiv s\pmod 2}W_r,\qquad M=\max_r W_r.
$$

Then

$$
\sum_r W_rF(B_{r\bmod2}\cup C_r)
\le P F(B)+M\bigl[F(B\cup C)-F(B)\bigr]. \tag{3}
$$

Indeed, first charge the $B_s$. Supermodularity and $F(\varnothing)=0$ give $\sum_sF(B_s)\le F(B)$. Then add the $C_r$ one by one, enlarging their predecessor sets to include all of $B$ and all previously added local labels. No increment decreases. Summing proves (3). Since $P\ge M$, upper bounds for $F(B)$ and $F(B\cup C)$ suffice. In the aligned comparison, $F(B)$ is exactly the value obtained by setting the ternary depth to zero.

Inequality (3) may still allow a label to be assigned different addresses in different cells. To retain its single actual address for $13\le q\le101$, fix a step and the preceding ranks under the common distribution of Section 4.2. Multiply the widths at this step by $q$, writing $\theta=q\delta_q$ and $u_i=q^{1-v_q(m_i)}$. The resulting charge has an additional factor $\gamma_q/q$. At each address $r$ choose numbers for the full set of labels satisfying

$$
0\le z_{ri}\le u_i,\qquad
\sum_i z_{ri}=\left(\sum_i u_i-\theta\right)_+.
$$

For every subset $I$ we have $\sum_{i\in I}z_{ri}\ge(\sum_{i\in I}u_i-\theta)_+$, because the total unallocated width is at most $\theta$. Thus one need charge only the actual labels compatible with $r$. Include the rank probabilities, $\gamma_q/q$ and $W_r$, and denote the accumulated charge per label by $H_{ri}$. A shared label then costs at most $\max_s\sum_{r\equiv s\pmod2} H_{ri}$, and a local label at most $\max_r H_{ri}$.

The computation uses this allocation on selected labels in finitely many rank states. Let $b,c$ be the total shared and local widths, respectively, and set $f(x)=(x-\theta)_+$. Select $k_0$ shared and $k_1$ local labels having exponent one at $q$. First set aside

$$
t_0=\min(k_0,f(b)),\qquad t_1=\min(k_1,f(b+c)-f(b)).
$$

At each address distribute $t_0+t_1$ arbitrarily among the selected labels, giving each at most 1. The remainder can be allocated within the two unselected types separately, since $f(b)\le b$ and $f(b+c)-f(b)\le c$. Use (3) for the remainder. Thus for each state deduct $P t_0+M t_1$ times the original factor, then add the common-address upper bound above. If only a lower bound on the state probability is used, the leftover probability mass retains its original charge.

The common transitions in Section 4.2 are bounded by those with the fixed density caps. The $(P-M)F(B)$ part of (3) can therefore be bounded using fixed transitions. For the compatibility of the allocation, unselected local labels and adaptive caps see [simultaneous charging modulo 6](E273-六个地址同时计价.md), [additional early deductions](E273-追加早段扣减.md) and [common adaptive transitions](E273-早段共用自适应转移.md).

### 5.4. Constraints in the dual bound for the later primes

Put $Y_s=F(B_s)$ and $Z_r=F(B_{r\bmod2}\cup C_r)-Y_{r\bmod2}$. The aligned cell and the actual subsets visible in that cell vary together. Nonnegativity and supermodularity imply

$$
\sum_s Y_s+\sum_r Z_r\le F(B\cup C).
$$

At $b=0$ we have $Z_r=0$, and $Y_s$ is independent of $b$. Increasing any rank coordinate cannot decrease $Z_r$. Indeed, first enlarge the predecessor set of the old $C_r$ from the old to the new $B_s$, then add the new local labels. Both $Y_s$ and $Y_{r\bmod2}+Z_r$ are nondecreasing and supermodular by the argument at the start of this section. We make no separate assumption of supermodularity for $Z_r$.

The function [lateprice](graphs/verifysix273.py) assigns each $W_{c,r}$ to both $Y_{r\bmod2}$ and $Z_r$. A nonnegative integer combination of the preceding inequalities suffices if the resulting coefficient of every variable dominates its required coefficient. For any positive shortfall, add that multiple of the full-cell constraint for the corresponding cell. A common positive error in the full-cell charges is paid at the maximum multiplier. The recomputation requires all residual shortfalls to be nonpositive. The variable indices and transfers are given in [Section 6.2 of the six-residue calculation](E273-六个地址同时计价.md).

## 6. Arithmetic estimates and the infinite remainder

### 6.1. The sum after alignment

Continue with the conditional reference ranks in each cell. For the low primes first consider $X=\prod_{p\le11}p^{T_p}$ with independent ranks satisfying $\Pr(T_p\ge k)=p^{-k}$. Conditioning on positive-rank indicators and truncated depths gives the distributions used in Section 5. Put

$$
T(q)=\prod_{13\le p<q}p^{K_p},\qquad
Z_q=\sum_{a\ge1}q^{-a}\sum_{d\mid T(q)}
\#\{u:2\mid u,\ u\mid X,\ q^adu+1\text{ is prime}\}.
$$

Every admissible modulus at step $q$ factors uniquely as $m=q^adu$ with $u$ 11-smooth and all prime factors of $d$ in $[13,q)$. After alignment its activation condition is $u\mid X$, $d\mid T(q)$. With fixed caps the required bound at a step is on $\mathbb E[\gamma_q(Z_q-\delta_q)_+]$, conditioned on the cell in use. With the adaptive caps of Section 4 we start from the same fixed-cap bound and subtract proved savings. Replacing primality by any necessary condition gives an upper bound. Deductions applied to an enlarged pool must also be justified for that pool.

For each $q$, the product $T(q)$ has finitely many coordinates and is almost surely finite. Any finite family can be compared directly with the enlarged pool. Equivalently one can start with a finite truncation of the labels and apply monotone convergence to the nonnegative functions. We estimate three ranges separately. See [the parameters](classical/high32.params) and [the guide to the arithmetic tables](E273-总表.md).

### 6.2. The range $13\le q\le101$

Write $y=\min(Z_q,\delta_q)$. Then $(Z_q-\delta_q)_+=Z_q-y$. The linear term can be summed using divisibility probabilities. Enumerating only some labels at a local rank state still gives a lower bound for the full $y$. A label failing a necessary condition can be removed from the linear term provided that the lower bound on the deduction does not use it either.

First compute the [full-cell charges with fixed caps](additive/early_bound.cpp), then apply the selected methods of Sections 4 and 5. The [integer tables](E273-共享整数表.md) specify when each further deduction applies and in which direction it is rounded. States for which no saving has been established retain the original charge.

### 6.3. The range $103\le q<5003$

Take $\delta_q=8/25$ and $h=\delta_q(q-1)$. Assign a threshold of $q^{-a}h/\tau(T(q))$ to each $a\ge1$ and $d\mid T(q)$, where $\tau$ counts positive divisors. These thresholds sum to $\delta_q$. Subtract the assigned thresholds and take the positive part of the sum within each block. Since $(x+y)_+\le x_++y_+$, any partition into disjoint exhaustive blocks gives an upper bound.

For $a=1$ and $qd\le M=3\cdot10^8$ use the following partition. Put $L=\lfloor M/q\rfloor$. Start with a divisor of $T(q)$ no larger than $L$. Visit the primes in increasing order. At each prime try to replace its exponent by the full exponent in $T(q)$ in a single step. At the first replacement that would exceed $L$, stop without making that replacement. Denote the final divisor by $d$, write $T(q)=de$, and let $r$ be the smallest prime factor of $e$, with $r=\infty$ if $e=1$. Let $A$ be the part of $d$ supported on primes below $r$, and $B=d/A$.

The divisors leading to this $d$ are exactly $bB$ with $b\mid A$. Indeed, the exponents below $r$ can all be filled without exceeding $d$, and the attempt at $r$ has the same outcome for all these starting divisors. Conversely, no exponent at or above $r$ has changed. For $e>1$ the stopping criterion is $d r^{v_r(e)}>L$. Since $\gcd(A,Be)=1$, after factoring out $1/q$ the block receives threshold $h\tau(A)/\tau(T(q))=h/\tau(Be)$. See the [divisor-block lemma](E273-中段约数块.md). The other ranges and all higher powers are estimated separately. See also [individual terms](E273-中段紧化.md), [the four initial blocks](classical/E273-中段前四段技术附录.md), [the middle-range remainder](classical/E273-中段余项技术附录.md) and [compatibility of the estimates](classical/E273-compatibility.md).

Some calculations also enforce the same address for a modulus at different ranks. Group labels by $n=qd$ and $u/u^*$, where $u^*$ is obtained by truncating the five low-prime exponents at $5,3,1,1,1$. Within each auxiliary expression use only local labels of equal width with a common visibility condition. For a fixed cell $c$ let $A_c$ be the visible positions in the group. At deeper ranks these positions become active or inactive together.

The successive deletion increments in the full set are nonincreasing. For a subset assigned to a given address $r$, put its visible members in the last available positions. The full-set increments at the positions are unchanged. A deletion increment within a subset is at most the full-set increment in the same order. Let $F_c(j)$ denote the sum of the $j$ smallest increments, including the original probability of the cell. The charge of a subset $S$ assigned to one address is at most

$$
g(S)=\max_r\sum_c W_{c,r}\,F_c(|A_c\cap S|)/\mu_c,
$$

where $\mu_c$ is the cell probability. Bound all partitions of a group by the recurrence

$$
D(\varnothing)=0,\qquad D(U)=
\max_{\substack{S\subseteq U\\\min U\in S}}
\{g(S)+D(U\setminus S)\}.
$$

After removing those labels the remaining function is the original supermodular function restricted to a fixed subset, so the original dual bound for the later primes still applies. For the correction needed when switching from the original dual to the actual weights $W$ for the extracted terms, see [Section 5 on common addresses](highgain/E273-约数块共用地址.md). The full algorithm is in [exchanging labels within a block](highgain/E273-同块标签交换.md). The [aggregation of unextracted terms](highgain/E273-未取出单项的合并.md) is used only in combinations for which compatibility has been proved.

The [technical appendix on later deductions](highgain/E273-晚段扣减技术附录.md) specifies which errors may be shared between tables, the disjointness of the deductions and the corresponding integer upper and lower bounds.

### 6.4. The unbounded range $q\ge5003$

Here too we calculate cell by cell. The explicit sieve, classification by low ranks, threshold allocation and remainders are described in [rank integration from 5003](classical/E273-near.md), [the hybrid wheel sieve](classical/E273-hybrid.md) and [the enlarged charge](classical/E273-expansion.md). We include the last step of the [infinite-tail estimate](classical/E273-tail.md) to make explicit that there is no cutoff on the largest prime factor.

Take $Q=2^{39}$. For $x\ge11$ define

$$
M_3(x)=\mathbb E\left[\left(T_2
\prod_{3\le p\le11}(1+T_p)
\prod_{13\le p\le x}(1+K_p)\right)^3\right],
$$

where the products run over primes. By the tail-sum formula, introducing a new prime $p$ multiplies this quantity by

$$
1+\gamma_p\sum_{k\ge1}\frac{(k+1)^3-k^3}{p^k}
=1+\gamma_p\frac{7p^2-2p+1}{(p-1)^3}.
$$

For $x=2^jQ$ with $j\ge0$, each prime in $(x,2x]$ divides $\binom{2x}{x}\le4^x$. Since each exceeds $2^{39}$, there are at most $2x/39$ of them. Each multiplier is at most $1+14.1/x$, so

$$
M_3(2x)\le \exp(28.2/39)M_3(x)<\tfrac52 M_3(x).
$$

Dropping primality and summing over all even divisors gives

$$
Z_q\le \frac{T_2\prod_{3\le p\le11}(1+T_p)\,\tau(T(q))}{q-1}.
$$

In the final range $\gamma_q=2$ and $\delta_q=1/2$. The inequality $2(z-1/2)_+\le32z^3/27$ for $z\ge0$ bounds the expected contribution of $(x,2x]$ by

$$
\frac{32}{27}\frac{2x}{39}\frac{M_3(2x)}{x^3}.
$$

The growth estimate just proved gives a geometric majorant of ratio $5/8$. Summing it gives at most

$$
\frac{32}{27}\frac{2}{39}\frac52\frac83\frac{M_3(Q)}{Q^2}.
$$

This is unconditional mass. If it is used as a common positive error $e$ across cells, then for nonnegative cell coefficients $u_c$ the amount to add is $e\max_c u_c/\mu_c$. Indeed, the unconditional cell errors satisfy $e_c\ge0$ and $\sum_c e_c\le e$, and the conditional error in cell $c$ is $e_c/\mu_c$. The common error of a table cannot be assigned in advance to a chosen cell.

## 7. From the numerical inequalities to the original question

### 7.1. Strict comparison

For any choice of the projections and internal addresses still free at a prefix, a cover implies the lower bound $T$ of Section 2. Let $C$ be the sum of the upper bounds on the low-prime charge, the smooth remainder and the high-prime charge in a test. To obtain the strengthened assertion of Section 1.2, the certificate must establish $C<T$ and apply to all the addresses under consideration. When the domain is split, the union of the certified domains must contain all possible choices.

Apply the reductions of Section 1 at each internal node. If all 303 roots satisfy the strengthened assertion, the supposed finite cover cannot exist. Neither the number of moduli nor the largest modulus is bounded in the question. Sections 3.3 and 6.4 account for arbitrarily large remaining moduli.

The checks recompute the bounds from integer weights and nonnegative multipliers. Upper charges are rounded up, deductions down. Any positive residual in a linear programming bound must be paid using a valid upper bound for the corresponding quantity. Floating-point calculations are used to find weights. The comparisons in the proof use the exact rational values, including when a displayed ratio rounds upwards to 1.

### 7.2. Components of the computation

The [Linux instructions](REPLAY.md) describe the required inputs. The [replay driver](graphs/replay273.py) gives the order and parameters of the checks. See the [domain appendix](graphs/E273-证书域技术附录.md) for the hypotheses on transferred cases. The technical appendices linked here are in Chinese.

1. The initial stages use the initial jobs in the replay driver. The first line of each `cert.gz` file for the large batches specifies a verifier and its parameters. Each subsequent line gives a prefix and its integer weights. See [Appendix G](graphs/E273-整组低段的证明.md) and [Appendix H](graphs/E273-整组高段的证明.md) for the batch estimates, including the integer ranges and the final comparison. For variants using concentration of one-axis groups, common parity assignments and inherited bounds on subtrees, see [thresholds for one-axis groups](E273-低轴阈值与纯组集中.md), [parity and simultaneous activation](E273-奇偶归属与同时激活.md) and [compression of the full pool](E273-全池压缩.md).
2. For the remaining difficult cases, [checkgrove273.py](graphs/checkgrove273.py) recomputes the inequalities for each selected strategy. The correspondence between method suffixes and tables is given in the [integer tables](E273-共享整数表.md). Only successful tests entered in the `verified` records are used from this stage. A certificate that restricts subsequent choices counts only for the child prefixes it lists.
3. Two further cases at root 29 split the projection domains of moduli 96 and 108. See [projecting an individual modulus](E273-指定单个模数的投影.md) and [pincover273.py](graphs/pincover273.py). Among the other early strategies stored separately, 25 prefixes remain after excluding those already covered by ancestors. These can all be tested by [direct273.py](graphs/direct273.py) with the same `aq96` calculation and iteration parameter 51. The largest recorded upper bound on the charge ratio is $0.995794418383590$.
4. [coverindex273.py](graphs/coverindex273.py) regenerates the outer tree from every root. It stops at a prefix covered by a certificate and reports a gap if there is neither an applicable certificate nor a deeper one. [select273.py](select273.py) checks the [initial rational dual certificates](coverreview/E273-有理对偶技术附录.md), and [transport273.py](graphs/transport273.py) handles the box inclusions. The traversal checks coverage of the domains. The local inequalities and the upper and lower bounds in the arithmetic tables require their respective verifiers and mathematical arguments.

**Computational result and remaining verification.** At the first closure on 30 December 2026, the traversal read 1,153,917 inequality records from 510 batch certificate files. Together with the initial dual certificates, individual tests and transfers, the resulting tree terminated at 1,187,339 prefixes across all 303 roots. The traversal reports no uncovered prefix. This establishes the finite coverage check for the recorded domains. The proposed negative answer depends on the validity of all invoked inequalities and the estimates supporting their tables. For the inputs and a separate replay procedure see the [data release](https://github.com/peilinliu66-dev/erdos-273-shifted-primes/releases/tag/e273-data-1) and the [instructions](REPLAY.md).

## Acknowledgements and sources

The reference ranks, the choice of parameters in the early prime range, and the compression of two prime coordinates draw on [Pérez's research notes](https://github.com/sergiopereez/erdos-273/tree/ed6ea538330d6f13715472b260fc74db45e1bc7d/notes). The division into prime powers and divisor blocks, wheel sieves and second-moment estimates for truncated savings also draw on his work, including Notes 8 and 14 and [Note 18](https://github.com/sergiopereez/erdos-273/blob/ed6ea538330d6f13715472b260fc74db45e1bc7d/updates/2026-12-27/Note-18.md). The adaptive density idea in Section 4 is indebted to [Dai, H. Li, J. Li and Yi](https://arxiv.org/pdf/2611.15110#page=16). Dot's H09 work contributed the forest-based overlap idea and the fixed-marginal avoidance idea used in Section 3.2. [Fahd AfwAllah's computations](https://github.com/srfahd/erdos-273) address related restricted families. The argument here uses no unpublished external numerical exclusions as premises.
