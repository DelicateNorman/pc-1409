# Acín violation near maximally mixed one-body marginals

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

## Statement

Write $I_*(\psi)$ for the maximum of the [PC-1409](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1409) functional over two labelled rank-one projective measurements per party on three qutrits. For a pure unit state let
$$
 d=\frac12\sum_{P=A,B,C}\|\rho_P-I_3/3\|_1
$$
with trace norm. Explicitly, for $p^h_{ijk}$ denoting the probability that the three labels sum to $h$ modulo three, we maximize
$$
 p^0_{111}+p^1_{122}+p^1_{212}+p^1_{221}+2p^0_{222}-p^2_{211}-p^2_{121}-p^2_{112}.
$$
We prove
$$
 I_*(\psi)\ \ge\ \frac{37\max(1-6d,0)^2+7}{12}.                 \tag{1}
$$
In particular every pure state with **all three one-body marginals maximally mixed** has value at least $11/3$. Every pure state with $d<(1-\sqrt{29/37})/6$ admits strict violation. A second sufficient condition, in terms of a three-dimensional subspace, is given below. We do not settle the question for arbitrary entangled pure states.

The problem is discussed at the end of [Chen, Deng and Hu](https://arxiv.org/abs/0802.0125v2). [Yu et al.](https://arxiv.org/abs/1205.1179) use a different, binary Hardy inequality. Here every outcome is retained and the Bell settings are genuine three-outcome measurements. Local invertible filters will occur only in a proof about state geometry.

## A subspace test

Use indices modulo three, $X|j\rangle=|j+1\rangle$, and
$$
 v_k=\frac1{\sqrt3}\sum_{a=0}^2 |a,a-k,a+k\rangle,
 \qquad K=\operatorname{span}\{v_0,v_1,v_2\}.
$$
These are the normalized Cartan generators of [Di Trani, de Graaf and Marrani, Sec. 7](https://arxiv.org/abs/2305.01270v1), up to ordering. Every unit vector in $K$ has the stated maximally mixed marginals. The nine triples have distinct projections on any two positions, and each $v_k$ uses all three symbols once at each position. Let $\Pi$ project orthogonally onto $K$ and set
$$
 s=\max_{U=U_A\otimes U_B\otimes U_C}\|\Pi U\psi\|^2,
$$
where the factors are unitary. Our first bound is
$$
 I_*(\psi)\ge\frac{37s+7}{12}.                               \tag{2}
$$
Thus overlap squared greater than $29/37$ with even one locally rotated unit vector in $K$ suffices.

### Two explicit settings

Write $\omega=e^{2\pi i/3}$, $\eta=e^{2\pi i/18}$,
$$
 (z_0,z_1,z_2)=(\eta^{-5},\eta^6,\eta^{-1}),
 \qquad (r_0,r_1,r_2)=(1,\omega^{-1},\omega).
$$
Use identical setting operators at each party,
$$
 M_1|j\rangle=z_j|j-1\rangle,\qquad
 M_2|j\rangle=z_j r_j|j-1\rangle.
$$
These unitary cycles have phase products one and trace zero. Each has simple eigenvalues $1,\omega,\omega^2$. Label their eigenprojectors $0,1,2$ in that order.

Let $B$ be the resulting Bell operator. For settings $i,j,k$, the probability of sum $h$ is
$$
 p^h_{ijk}=\tfrac13+\tfrac23\operatorname{Re}
 \big(\omega^{-h}\langle M_i\otimes M_j\otimes M_k\rangle\big).
$$
In order of the number of second settings $0,1,2,3$, the target residues are $0,2,1,0$ and coefficients $1,-1,1,2$, respectively. The constant term is $(1-3+3+2)/3=1$. Thus $B=I+(T+T^*)/3$, where $T$ lowers each index by one and multiplies the input triple $a,b,c$ by
$$
 E_{abc}=z_a z_b z_c\big[1-\omega(r_a+r_b+r_c)
 +\omega^2(r_a r_b+r_b r_c+r_c r_a)+2r_a r_b r_c\big].
$$
Direct substitution gives $E_{000}=E_{222}=6$, $E_{111}=3$ and $E_{abc}=3$ for three distinct symbols. With exactly two equal symbols $|E_{abc}|=3$. These evaluations are also checked in the accompanying exact script.

Average $B$ over conjugations by $L^j$, $j=0,1,2$, with $L=X^{\otimes3}$. Denote this average by $H$. Each simultaneous-shift cycle of length three is invariant. On it $H$ has the same formula with $T$ replaced by $\bar E L^{-1}$, where $\bar E$ denotes the cycle mean. On the three cycles supporting $K$ these means are $5,3,3$, in order. Hence
$$
 Hv_0=(13/3)v_0,\qquad Hv_1=3v_1,\qquad Hv_2=3v_2.
$$
The two other eigenvalues on each such cycle equal $1-\bar E/3\ge-2/3$.

Let $S$ be the nine-dimensional span of the basis triples of sum zero, with projector $P_S$. Write $D|a\rangle=\omega^{a^2}|a\rangle$. Average $H$ further under conjugations by the three powers of $D^{\otimes3}$ to get $H'$. Lowering all indices changes their sum of squares by $-2(a+b+c)$ modulo three. On $S$ the operator stays unchanged. On $S^\perp$ the off-diagonal terms cancel, leaving the identity. Thus $K$ reduces $H'$ and
$$
 H'|_{K^\perp}\ \succeq\ (I-\tfrac53 P_S)|_{K^\perp}.       \tag{3}
$$

### Four choices of local basis

Use the four product unitaries
$$
 \mathcal U=\{I\}\cup\{(F D^u)^{\otimes3}:u=0,1,2\},
 \qquad F_{ab}=\omega^{ab}/\sqrt3.
$$
On $K$ the tensor cube of $D^u$ gives phases $\omega^{2u k^2}$. In the tensor cube of $F$, summing over $a$ forces output index sum zero, and the induced matrix on $K$ has entries $\omega^{-jk}/\sqrt3$. Thus all four preserve $K$. For a unit vector in $K$ with coefficients $q_k$, they give twelve coefficient probabilities
$$
 |q_j|^2,\qquad \frac13\left|\sum_k q_k\omega^{2u k^2-jk}\right|^2.
$$
Their sum is four and the sum of their squares is two. Indeed, in the squared-probability expansion, summation over $j,u$ requires the two pairs of indices to have the same sum and sum of squares in $\mathbb F_3$. This fixes the unordered pair, since the product follows from these two sums. The nine Fourier probabilities therefore contribute $2-\sum_j |q_j|^4$. In each basis the largest probability dominates the sum of the three squared probabilities. Hence the **average** of the four largest probabilities is at least $1/2$.

We also have
$$
 \sum_{U\in\mathcal U}U^* P_S U=I+3\Pi.                   \tag{4}
$$
Let $Z|a\rangle=\omega^a|a\rangle$, $M=Z^{\otimes3}$. Then $L$ and $M$ commute, $S$ is the fixed space of $M$, and their joint fixed space is $K$. Since $F^*ZF=X$ and $D^{-u}XD^u=\omega^{-u}XZ^{-2u}$, the four summands project onto the fixed spaces of $M$ and $LM^{-2u}$ for $u=0,1,2$. For joint eigenvalues $\omega^m,\omega^n$ of $L,M$ respectively, the conditions are $n=0$ and $m-2un=0$ modulo three. The pair $(0,0)$ satisfies all four. Every other pair satisfies exactly one. This proves (4).

After a maximizing local rotation for $s$, apply each $U$ and then a power of $I\otimes X\otimes X^{-1}$ that moves the largest coefficient in the $K$ projection to $v_0$. These shifts preserve both $K$ and $S$. For $s>0$, use the probability calculation on the normalized projection. The average contribution from $K$ to the expectation of $H'$ is at least $3s+(4/3)(s/2)=11s/3$. When $s=0$ use arbitrary shifts. By (3) and (4), the contribution from $K^\perp$ averages at least
$$
 (1-s)-\tfrac53(1-s)/4=7(1-s)/12.
$$
The sum gives (2). At least one of the $4\cdot3\cdot3$ choices in this average achieves the stated lower bound. Each choice changes only local bases and uses the two ordinary projective settings per party.

## From marginal distance to subspace overlap

We prove $\sqrt{s}\ge1-6d$. The argument at $d=0$ is independent of the finite enumeration below.

### A dense family

The set of images of $K$ under invertible product matrices is dense in the full complex tensor space. Here are details to avoid assuming this assertion for singular states. Consider the polynomial action map on three invertible matrices and the coefficient vector. At $v_0$ the 18 off-diagonal infinitesimal matrix directions give, up to scale, the 18 distinct basis triples with exactly two equal entries. At $v_0+\epsilon(v_1+v_2)$ for sufficiently small nonzero $\epsilon$ they remain independent and supported on those triples, since a single changed index breaks the sum-zero condition.

On the nine remaining entries divide the differential entrywise by the corresponding nonzero amplitude. Traceless diagonal directions give the six-dimensional space of functions
$$
 f(a)+g(b)+h(c),\quad a+b+c=0,\quad
 \sum f=\sum g=\sum h=0.
$$
The three centered function spaces are mutually orthogonal under the uniform measure because each pair of coordinates is uniform. The three coefficient directions span functions of $a-b$, orthogonal to the first six since $a-b$ is independent of each single index. Thus the differential is onto. The image contains a Euclidean open set and is Zariski dense. By [Chevalley's theorem](https://stacks.math.columbia.edu/tag/054K) the image is constructible. A dense constructible subset of irreducible affine space contains a nonempty Zariski open set, hence is Euclidean dense.

Both $d$ and $s$ are continuous, the latter by compact maximization. We can therefore work on this family and normalize. Singular value decompositions, with outer unitaries absorbed into the choices of local bases, reduce matters to
$$
 x=Vv,\qquad y=Rx/\|Rx\|,
$$
where $v$ is unit in $K$, $V$ is a product unitary, $R$ is a product of positive diagonal matrices and $y$ represents the given state. In particular $\sqrt{s}\ge|\langle x,y\rangle|$.

### A finite separation bound

Put $p_{ijk}=|x_{ijk}|^2$ and $q_{ijk}=|y_{ijk}|^2$. On common support the sign of $q-p$ is the sign of an additive score $f_i+g_j+h_k-t$, by taking the logarithm of $q/p$. Use the same score formula from the diagonal scalings even off support. Perturb the threshold slightly so every score is nonzero and all signs at nonzero differences are preserved. Cells with zero difference require no particular sign. Sort each array increasingly. The three one-coordinate marginals of $p$ are uniform.

First, if $d=0$ then those of $q$ are also uniform. Pairing $q-p$ with the original additive score gives zero by the marginals. Every nonzero difference would contribute strictly positively. Hence $p=q$ and $x=y$ since phases agree. To handle any limit state with $d=0$ directly, take an approximating sequence from the dense family and pass to a subsequence with fixed strict sign pattern after perturbation. Pair with any one fixed realizing score of that subsequence. The pairing tends to zero, forcing $\|p-q\|_1\to0$ by its fixed positive minimum absolute score. Thus $|\langle x,y\rangle|=\sum \sqrt{pq}\ge\sum\min(p,q)\to1$, and continuity gives $s=1$ at the limit.

For the quantitative bound we use this elementary finite fact. Every strict sign pattern of a sorted additive score on the $3\times3\times3$ grid can be realized with each array of the form $(0,a,b)$ for integers $0\le a\le b\le6$ and with half-integer threshold.

Here is an exhaustive certificate, implemented in the standard-library file **verify.py**. A monotone pattern is specified by nine heights $h_{ij}$, the number of positive symbols in the last coordinate at $(i,j)$. These are nondecreasing both down and across. All such arrays are obtained in row order by taking each height from the maximum of its upper and left neighbors (missing neighbors count as zero) through three. There are 980. For each of $28^3$ triples of integer arrays of the displayed form, start with zero heights and insert the 27 cells in order of decreasing sum, handling ties together. Record the initial heights and those after each group. These correspond to half-integer cuts and cover 976 distinct patterns. In each of the four missing patterns, the two lists
$$
 (012,120,201),\qquad (021,102,210)
$$
are strictly on opposite sides. Each list has identical multiplicities in each coordinate, so their total scores coincide. This rules out strict additive separation and completes the finite check.

For the resulting bounded score $S$ we have
$$
 \tfrac12\sum|q-p|\ \le\ \sum S(q-p)
 \ \le\ 6\sum_{P=A,B,C}\tfrac12\|q_P-p_P\|_1\ \le\ 6d.
$$
Here $p_P,q_P$ are classical marginals. The middle inequality follows by the range of each array, since the marginal difference sums to zero. The last follows by trace-distance contraction under measurement. Since the amplitudes have identical phases on their common support,
$$
 \sqrt{s}\ge\sum\sqrt{p q}\ge\sum\min(p,q)
 =1-\tfrac12\sum|p-q|\ge1-6d.
$$
Continuity completes the proof of (1). The finite calculation is solely for the explicit neighborhood size. No optimality of the violation bound or of that neighborhood is claimed.
