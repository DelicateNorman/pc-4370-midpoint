# Exact noise thresholds for sequential quantum sign words

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-4370 / Partial solution / 18 December 2026

## 1. Three boundary points

Can all ordinary quantum Bell tests on independent copies certify the existence of one sequential quantum model? This is PC-4370 [1], from Gallego et al. [2]. We determine part of the **time-ordered quantum** (TOQuant) boundary for the test family of Titov [3]. We also find the structure forced by equality at one point. We do not decide whether passing *every* allowed test on *every* finite number of copies implies membership in TOQuant.

Take $k\ge2$ and $n=2^k$. Alice chooses $(i,b)\in[k]\times\{0,1\}$ and returns a sign $a$. Bob first enters $y\in\{-1,1\}^k$ and gets a flag $H$; only then does he enter $j\in[k]$ and obtain a sign $z$. Write $P_{k,p,v}$ for
$$
 \begin{aligned}
 P(a,1,z\mid i,b,y,j)&=p(1+azv\,{\bf1}_{i=j}y_j^b)/4,\\
 P(a,0,z\mid i,b,y,j)&=(1-p){\bf1}_{z=1}/2 .
 \end{aligned}                                                     \tag{1}
$$
Here $p,v\in[0,1]$. The prefix law of $(a,H)$ does not depend on $j$, and neither lab can signal to the other.

**Theorem 1.** Each row below gives the *maximum* success probability at the indicated visibility and the *maximum* visibility at that success probability, both in TOQuant and in its closure:
$$
 \boxed{\begin{array}{c|c|c}
 &p&v\\ \hline
 \text{midpoint}&1/2&\sqrt{(1+1/k)/2}\\
 \text{one redundancy}&2/n&\sqrt{1-1/(2k)}\\
 \text{two redundancies}&4/n&\sqrt{1-1/k}
 \end{array}}                                                       \tag{2}
$$
At $k=2$ the first two points coincide, and the last is the familiar point $(1,1/\sqrt2)$. At $k=3$ the first and last coincide. For instance at $k=4$, success $1/8,1/4,1/2$ permits visibility exactly up to $\sqrt{7/8},\sqrt{3/4},\sqrt{5/8}$, respectively. The rectangles below these pairs follow by independently discarding successes (returning the dummy sign) and randomizing Bob's successful answer.

Titov [3] determined the optimal asymptotic success exponent via entropy and Hamming balls. That exponent does not give these finite optima. For example at $k=4,v=\sqrt{3/4}$ the ball in [3] has radius zero, giving $1/16$, while its entropy upper bound exceeds $1/4$ (binary entropy at $(1-1/\sqrt2)/2$ exceeds $1/2$). Our bounds use the operator that dominates **all** successful substates. No Hilbert space dimension budget or uniform distribution after success is required. We adapt the pretty-good measurement and parity methods of [4,5] and lift known random access codes [5–7] to full sequential behaviors. The cost of reproducing the answer statistics in addition to encoding the word is treated in §5.


## 2. A bound from the successful assemblage

For an arbitrary experiment in this scenario let $p$ be success averaged over uniform words. At $p>0$ define the score by
$$
 pg=\mathbb E_{y,j,b}\,\mathbb E[az\,y_j^b{\bf1}_{H=1}\mid(j,b),y,j],
$$
using uniform independent inputs in the outer average. This has $g=v$ in (1). We prove
$$
 \boxed{kp(2g^2-1)\ \le\ \min\{1-p,\ (k-2)p+2/n,\ (k-3)p+4/n\}.} \tag{3}
$$
The three terms separately give the upper bounds in the three rows of (2), by substitution and rearrangement. For instance the last says $p[3-2k(1-g^2)]\le4/n$. We may take $g\ge0$ by reversing successful signs.

First suppose Alice has finite initial support. Write $\rho$ for her density matrix. Bob's first success steers a substate $0\le\sigma_y\le\rho$ independent of $j$; the final sign splits it as $\sigma_y=\sigma_{yj}^++\sigma_{yj}^-$. Put
$$
 S=\mathbb E_y\sigma_y,\quad p=\operatorname{tr}S,\quad
 \Delta_B=\mathbb E_y\chi_B(y)\sigma_y,\quad \chi_B(y)=\prod_{i\in B}y_i,
 \qquad X_B=S^{-1/4}\Delta_B S^{-1/4}.
$$
Inverses act on the support and vanish elsewhere. Every $\sigma_y$ is supported on $S$. Use a subscript $j$ for the singleton $\{j\}$ and let $L=\sum_j\|X_j\|_2^2$, where $\|\cdot\|_q$ denotes Schatten norm.

**From score to first-level energy.** As in [3, Eq. (2)], take Alice's observables $A_{jb}$ to be Hermitian reflections on one common space. Compress binary observables to the initial support, then dilate each contraction $B$ using diagonal blocks $B,-B$ and both off-diagonals $\sqrt{I-B^2}$; states are embedded in the first summand. Define, for $s=\pm1$,
$$
 M_{j,s}=(A_{j0}+s A_{j1})/2,\qquad |M_{j,s}|=T_j+sD_j .
$$
The two $M$'s anticommute and their squares sum to identity. Their magnitudes commute with both, so $T_j^2+D_j^2=I/2$. For $M=M_{j,y_j}$,
$$
 \operatorname{tr}[(\sigma_{yj}^+-\sigma_{yj}^-)M]
 \le\operatorname{tr}(\sigma_y|M|),
$$
since the gap is twice the sum of the traces against the opposite positive and negative parts of $M$. Thus
$$
 \begin{aligned}
 kpg &\le \sum_j\operatorname{tr}(S T_j+\Delta_j D_j)\\
 &\le\sqrt{kp}\sqrt{\sum_j\operatorname{tr} S T_j^2}
        +\sqrt L\sqrt{\sum_j\operatorname{tr} S D_j^2}\\
 &\le\sqrt{kp+L}\sqrt{kp/2}.
 \end{aligned}                                                       \tag{4}
$$

Indeed the two Hilbert–Schmidt pairings are between $\sqrt S,T_j\sqrt S$ and between $X_j,S^{1/4}D_j S^{1/4}$, respectively, summed over $j$. For the latter use
$$
 \operatorname{tr}SD_j^2-\|S^{1/4}D_j S^{1/4}\|_2^2
 =\tfrac12\|[\sqrt S,D_j]\|_2^2.
$$
The last step of (4) is scalar Cauchy–Schwarz, giving $kp(2g^2-1)\le L$.

**From first-level energy to word decoding.** Consider the pretty-good measurement on the success support. For words $y,u$ define the effects and unnormalized joint masses
$$
 F_u=S^{-1/2}\sigma_u S^{-1/2}/n,\qquad
 J_{yu}=\operatorname{tr}(\sigma_y F_u)/n .
$$
The effects sum to the support projection, so the joint mass is $p$. Direct expansion gives
$$
 \sum_{y,u}\chi_B(y)\chi_B(u)J_{yu}=\|X_B\|_2^2,\qquad
 \sum_B\|X_B\|_2^2=n\sum_y J_{yy}\le\sum_y\operatorname{tr}(\rho F_y)\le1. \tag{5}
$$
Here summing over all characters tests equality of words. In place of a bound on message dimension in [4,5], we used $\sigma_y\le\rho$. This works even if some words never succeed. Since $X_\varnothing=\sqrt S$, (5) gives $L\le1-p$. In fact, by Hölder applied to $\Delta_B=S^{1/4}X_B S^{1/4}$,
$$
 \sum_{|B|\ge2}\|\Delta_B\|_1^2\le p[1-p-kp(2g^2-1)].                  \tag{6}
$$
Let $h=h(y,u)$ be Hamming distance. Summing (5)'s first identity over singletons gives $L=kp-2\sum_{y,u}h J_{yu}$. The nonzero distances have mass at least $p-1/n$, and the odd distances have mass at most $p/2$ by the nonnegative character correlation for $B=[k]$. Now use both
$$
 h\ge{\bf1}_{h>0},\qquad h\ge 2{\bf1}_{h>0}-{\bf1}_{h\ {\rm odd}} .
$$
This gives the remaining two upper bounds on $L$ and proves (3).

**Closure.** Approximate the initial tensor-product state in trace norm by normalized compressions to finite Alice supports. Indeed truncate the spectral sum to finitely many vectors, approximate each by a finite sum of elementary tensors, and take the span of the Alice factors. Lost trace tends to zero and the compressed pure terms converge in trace norm by the rank-one difference bound. Apply the original instruments to these embedded states: each probability is the expectation of a fixed bounded effect and converges. The same holds in trace norm for each steered substate by contractivity. Thus (6) holds for the original realization, and (3), after multiplication by $p$, passes even to limits of behaviors. At $p=0$ the unnormalized score is zero. The structural equalities below concern exact finite-rank realizations only.


## 3. From a code to a sequential strategy

Suppose we have projections $E_y$ and Hermitian reflections $R_i$ on dimension $D$, for some $0\le\beta\le1$, satisfying
$$
 \operatorname{tr}E_y=pD,\qquad
 \operatorname{tr}(E_y R_i)=pD\, y_i\beta .                           \tag{7}
$$
Also use an answer space of dimension $m$ with $2k$ traceless Hermitian reflections $W_{i,s}$, pairwise orthogonal for the trace inner product and anticommuting within each pair of signs for the same index. One qubit per index, with Pauli $X,Z$, suffices; §5 economizes this.

Share a maximally entangled state of dimension $D$ and an independent one of dimension $m$. Bob first tests $E_y^{\mathsf T}$ on his code part, with yes denoting success. On failure he later reports $+1$; on success he measures $W_{j,y_j}^{\mathsf T}$ on his answer part. Alice measures
$$
 \begin{aligned}
 A_{ib}&=(tI+dR_i)\otimes W_{i,+}+(-1)^b(tI-dR_i)\otimes W_{i,-},\\
 v&=\sqrt{(1+\beta^2)/2},\quad t=1/(2v),\quad d=t\beta .
 \end{aligned}                                                      \tag{8}
$$
This squares to identity by anticommutation and $2(t^2+d^2)=1$. Using $\langle B\otimes C^{\mathsf T}\rangle=\operatorname{tr}(BC)/(Dm)$ on the combined entangled pair, tracelessness makes Alice fair on both branches and Bob fair on success. Orthogonality cancels every off-index successful correlator; on-index the unnormalized correlator is $p y_j^b(t+d\beta)=pv y_j^b$. This proves exactly (1), without any external random seed.

**Midpoint.** Use the Clifford encoding of parity-oblivious random access codes [7]. Take $D=2^{\lfloor k/2\rfloor}$ and $k$ pairwise anticommuting Hermitian reflections $R_i$. Explicitly, on $r=\lfloor k/2\rfloor$ qubits take $Z_1\cdots Z_{a-1}X_a$ and $Z_1\cdots Z_{a-1}Y_a$ for $1\le a\le r$, adjoining $Z_1\cdots Z_r$ for odd $k$. These are traceless and orthogonal. Then
$$
 E_y=\tfrac12\Big(I+k^{-1/2}\sum_i y_iR_i\Big)
$$
is a projection and (7) holds with $p=1/2,\ \beta=1/\sqrt k$. For the degenerate last row of (2) at $k=2$, use $D=1$, $E_y=R_i=I$, $d=0$ and $t=1/\sqrt2$ in (8); no bias condition is needed as its coefficient vanishes.

## 4. One and two redundancies

We give details of the codes from [5,6] to check **pointwise** bias and the normalization of the herald measurement. Fix $\ell=1$ or $2$ with $k>\ell$. In the word basis write $Z_i|y\rangle=y_i|y\rangle$ and let $X_i$ flip sign $i$. Put
$$
 G_i=Z_1\cdots Z_{i-1}X_i,\qquad C=Z_1\cdots Z_k .
$$
The $G_i$ anticommute pairwise and with $C$. For $\ell=1$ set $c_i=1/\sqrt k$, $Q=\sum_i c_i G_i$, $P=(I+Q)/2$. For $\ell=2$ set
$$
 (c_i,s_i)=\sqrt{2/k}\,(\cos\theta_i,\sin\theta_i),\quad
 \theta_i=(i-1)\pi/k,\quad Q=\sum_i c_i G_i,\quad U=\sum_i s_i\,\mathrm i G_i C,
 \quad P=(I+Q)(I+U)/4 .
$$
The two coefficient vectors are orthonormal by summing the $k$th roots of unity. Hence $Q,U$ are commuting Hermitian reflections. In both cases $P$ is a projection of constant diagonal $2^{-\ell}$: the single flips are off-diagonal, as is $QU$ because the repeated-index coefficient is zero.


On $\operatorname{ran} P$ of dimension $D=n/2^\ell$ set
$$
 E_y=2^\ell P|y\rangle\langle y|P,\qquad
 R_j=PZ_jP/\beta,\qquad \beta=\sqrt{1-\ell/k}.
$$
The $E_y$ are rank-one projections. For the reflections we claim
$$
 P(Z_j P Z_j)P=\beta^2 P.                                             \tag{9}
$$
Conjugation by $Z_j$ replaces $Q$ by $Q-2c_jG_j$, and $PG_jP=c_jP$ by taking the anticommutator with $Q$ between two $P$'s. This proves (9) for $\ell=1$. For $\ell=2$ the same statements hold for $U,s_j,\mathrm iG_jC$. In the expansion of the two factors of $Z_j P Z_j$, the two single changes after compression cost $c_j^2 P$ and $s_j^2P$ respectively. The product of changes contributes $\mathrm i c_j s_j PCP=0$ as $C$ anticommutes with $Q$. This proves (9).

For each set of flipped positions, $|P_{xy}|^2$ is independent of the starting word $y$. For one redundancy this follows immediately. For two, the single-flip amplitude at $i$ is a sign times $(c_i+\mathrm i\chi_{[k]}(y)s_i)/4$, and the double flip at $i<j$ has modulus $|c_i s_j-c_j s_i|/4$ by anticommutation. No larger flip occurs. Therefore
$$
 y_j\operatorname{tr}(E_y PZ_jP)=2^\ell\sum_x y_j x_j |P_{xy}|^2
$$
is constant in $y$ and equal to its average $2^\ell\operatorname{tr}(Z_jPZ_jP)/n=\beta^2$ by (9). Division by $\beta$ gives (7) with $p=1/D$. Together with (8) this proves Theorem 1.


## 5. Equality at half success

**Theorem 2.** Let $D_0=2^{\lfloor k/2\rfloor}$. In an exact realization of the midpoint of (2) with finite Alice marginal rank, that rank has form $D_0 m$ with
$$
 m\text{ even},\qquad m^2\ge 2k+1.                                    \tag{10}
$$
Conversely $D_0 m$ is attainable for even $m$ with $m(m-1)\ge2k$, or for powers of two satisfying (10). In particular the minimum is $4D_0$ for $2\le k\le7$ and $6D_0$ for $8\le k\le15$. This counts all shared information in the original quantum state. With an additional free shared random seed the minimum per-strategy rank budget is exactly $2D_0$ for every $k$.

**Forced word register.** First assume only equality of $p,g$ with the midpoint values, not the other entries of (1). Then $L=1-p=p$ and every higher Walsh coefficient vanishes by (5). Every step of (4) is tight. Let $K=\operatorname{supp}S$, and $v_*=\sqrt{(1+1/k)/2}$. With $t=1/(2v_*)$, equality in the last scalar pairing implies that the vector of square roots of the two trace sums equals $t(\sqrt{kp},\sqrt L)$. Thus equality in the two matrix pairings and the commutator bound gives
$$
 T_j\sqrt S=t\sqrt S,\qquad [D_j,S]=0,\qquad
 S^{1/4}D_jS^{1/4}=t X_j .
$$
Both $T_j,D_j$ reduce $K$. On $K$, $D_j^2=I/2-t^2 I=(t^2/k) I$, so $D_j=dR_j$ with $d=t/\sqrt k$ and $R_j$ a reflection commuting with $S$. Fourier inversion yields
$$
 \sigma_y=S(I+B_y),\qquad B_y=k^{-1/2}\sum_j y_jR_j .
$$

Positivity for $y,-y$ makes $B_y$ a contraction. The squares average to $I$, so each square equals $I$. Its degree-two coefficients give $\{R_i,R_j\}=0$ for $i\ne j$.

For fixed $y$ the two projections $P_\pm=(I\pm B_y)/2$ on $K$ are complementary. Compress $\rho\ge 2S P_\pm$ to their respective ranges. The lower bounds already use trace $2p=1$, so $\rho$ is supported on $K$ and the compressed inequalities are equalities. A positive matrix with zero diagonal block has zero corresponding off-diagonal blocks; apply this to $\rho-2S P_+$ to conclude $\rho=2S$. In particular, dilation has not enlarged the marginal rank.

**Forced answer operators.** For each $j,s$, take $W_{j,s}$ to be the spectral sign of $M_{j,s}$ (zero at zero). On $K$ its magnitude factor $|M_{j,s}|=t I+s d R_j$ is invertible because $k>1$. For $y_j=s$, equality in the positive-parts bound in §2 puts each $\sigma_{yj}^z$ on the corresponding sign eigenspace of $M_{j,s}$: the opposite part annihilates it, and it has no kernel component. Consequently
$$
 [W_{j,s},\sigma_y]=0,\qquad
 \sigma_{yj}^+-\sigma_{yj}^-=\sigma_y W_{j,s}.
$$
The average of these $\sigma_y$ at fixed $y_j=s$ is $S(I+s R_j/\sqrt k)$, with support exactly $K$. Hence $W_{j,s}$ reduces $K$ and is a reflection there. It commutes with $R_j$ by its own magnitude, and then with $S$ by this average. The other singleton coefficients on this slice are $S R_i/\sqrt k$ for $i\ne j$, proving commutation with **every** $R_i$. Removing the commuting invertible magnitudes from the anticommuting $M_{j,\pm}$ gives $\{W_{j,+},W_{j,-}\}=0$ on $K$.

**Orthogonality for the full behavior.** Now use (1). For any $B$ commuting with every $R_l$,
$$
 \operatorname{tr}(S R_i B)=\operatorname{tr}(S R_i R_j B)=0\quad(i\ne j)
$$
by conjugation by $R_j$ and $R_i$, respectively. In particular the zero Bob means give $\operatorname{tr}(S W_{j,s})=0$. For $i\ne j$ the two zero correlators for $b=0,1$ give, by sum and difference,
$$
 0=\operatorname{tr}\big(\sigma_y W_{j,y_j}(t I+r d R_i)W_{i,r}\big),
 \qquad r=\pm1 .
$$
Average at fixed $y_j=s$. Only $t\operatorname{tr}(S W_{j,s} W_{i,r})$ survives. Within a pair the corresponding product has zero weighted trace by anticommutation and commutation with $S$. Thus $I$ and the $2k$ answers are linearly independent over the complex numbers.


**Rank count.** Diagonalize jointly the commuting reflections $\mathrm i R_{2h-1}R_{2h}$ for $h\le\lfloor k/2\rfloor$. Conjugating by $R_{2h-1}$ toggles just sign $h$, so all $D_0$ joint eigenspaces have the same dimension $m$. Every answer preserves these spaces and the restrictions are unitarily intertwined by these toggles, simultaneously for all answers. Thus a linear relation on just one space would hold on all of $K$, proving $m^2\ge2k+1$. An anticommuting answer pair interchanges the two equal-dimensional sign spaces of either member via the other, forcing $m$ even.

**Small answer spaces.** In (8) we need $k$ orthogonal pairs. For even $m=2q$, partition the edges of the complete graph on $m$ vertices into $m-1$ perfect matchings: take vertices $\infty$ and residues modulo $m-1$, pair $\infty$ with $a$ and pair $a+h$ with $a-h$ for $1\le h<q$, one matching per $a$. Each finite edge has a unique midpoint. Number and orient the $q$ edges of each matching arbitrarily. On edge $u=0,\ldots,q-1$ use the block
$$
 \begin{pmatrix}0&\alpha_u\\ \overline{\alpha_u}&0\end{pmatrix},
 \qquad \alpha_u=\exp(2\pi\mathrm i\,u l/q).
$$
For each $0\le l<q$, pair this block sum with the one obtained by multiplying every phase by $\mathrm i$. They anticommute on every edge. Within a matching, trace products are twice the real parts of the phase vector inner products, hence vanish for distinct matrices. Different matchings have disjoint supports. This gives $m(m-1)/2$ pairs.

For $m$ a power of two, the $m^2-1$ nonidentity Pauli strings are orthogonal and traceless. Their anticommutation graph has degree $m^2/2$: multiplying strings modulo phase by a fixed anticommuting string exchanges the commuting and anticommuting sets among all strings. A maximum matching leaves only one vertex unmatched. Indeed two unmatched vertices would be nonadjacent and have all neighbors matched. Each matched edge can contribute at most two incidences to the two neighbor lists, or it could be replaced by two edges. The total degree $m^2$ exceeds the number of matched vertices. This proves the stated attainability bounds.

**Free seed.** If one first samples a shared classical variable, apply (3) to each conditional strategy. Its unnormalized score is at most
$$
 f(p)=\sqrt{((k-1)p^2+p)/(2k)} .
$$
This is strictly concave on $[0,1]$ by differentiation on $(0,1]$ and continuity at zero. To attain $f(1/2)$ at mean success $1/2$, almost every component must have $p=1/2$ and the same optimal score. The forced word and answer operators above already imply even $m$ before using off-index data. Conversely use a single answer qubit with the same Pauli pair at all indices. Multiply Alice's answer by an independent shared fair sign indexed by $i$, and Bob's successful answer by the same table's entry at $j$. This cancels all off-index correlations on averaging and keeps (1) otherwise. This proves Theorem 2.


## 6. What this distinguishes

For $k\ge4$ fix $v=\sqrt{1-1/k}$. Throughout
$$
 4/2^k < p \le 1/2
$$
the behavior is outside even the TOQuant closure, yet gives ordinary **local** correlations for arbitrarily many copies with the recursive sign restriction of [8, §§2–3]. At the left endpoint a sequential quantum realization exists. The restricted-test assertion uses [8] directly: after preparation, fixing coins and padding calls, require a pivot copy whose successful sign cannot affect any successful effective label $(j,y_j)$ at fixed flags and other signs. Deletion must work recursively in both flag branches. The perfect-word simulation there applies at $p\le1/2$. Bob independently flips each successful sign with probability $(1-v)/2$ before using it. For fixed flip coins this merely relabels sign prescriptions and preserves the pivot property. Copies partially used in preparation still have local continuations as in [8], with the same extra sign noise.

We use no restriction on Bob's later choice when deriving (3). It is the **operational** conclusion above that requires the pivot hypothesis. Cyclic dependencies outside it are not settled; nor do we compute the entire noisy boundary. Compare the general operator approach [9] and the use of anticommutators in [10]. Our optimality and rank arguments are analytic and do not depend on a hierarchy converging to the tensor-product set.

## References

1. [Physics Commons PC-4370](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4370), problem statement and current status.
2. R. Gallego, L. E. Würflinger, R. Chaves, A. Acín and M. Navascués, [Nonlocality in sequential correlation scenarios](https://arxiv.org/abs/1308.0477), Definitions 5–6 and Open Problem 3.
3. D. Titov, [PC-4370 #3063](https://github.com/OpenRSI-Foundation/physics-commons/issues/3063), [A sharp success exponent for sequential quantum tests of a sign word](https://github.com/DTitovAI/physics-commons-research/blob/823093760e76e8d5b3dc629a6aa2430a3a7191d9/pc-4370-quantum-word/proof.md), setup, Eqs. (1)–(3) and achievable exponent.
4. S. Tan and S. A. Jafar, [Optimal Average Success Probabilities of Binary (n, n - 1) and (n, n - 2) Quantum Random Access Codes](https://arxiv.org/abs/2607.10414), §2 and Eqs. (23)–(48), Hamming distortion and parity.
5. T. Suzuki, [Exact Rigidity of Optimal (n, n - 1) Quantum Random Access Codes](https://arxiv.org/abs/2612.05055), §§2.3, 3 and Appendix F, compression codes and pretty-good measurement bounds.
6. S. Akibue, R. Raymond, S. Tamaki and K. Teramoto, [Measurement Geometry for Quantum Random Access Codes: Beyond Nayak Bound and Toward Optimality](https://arxiv.org/abs/2606.12700), §6, in particular Theorem 4 (up to the sign convention for the second axis).
7. A. Chailloux, I. Kerenidis, S. Kundu and J. Sikora, [Optimal bounds for parity-oblivious random access codes](https://arxiv.org/abs/1404.5153), Theorem 1 and §4.1.
8. X. Zhang and Z. Cui, [PC-4369 #3280](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280), [An inverse-copy separation for operational locality](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md), §§2–3, Theorem 2.
9. J. Bowles, F. Baccari and A. Salavrakos, [Bounding sets of sequential quantum correlations and device-independent randomness certification](https://arxiv.org/abs/1911.11056), §§2.2, 3.1.
10. J. Kaniewski, M. Tomamichel and S. Wehner, [Entropic uncertainty from effective anti-commutators](https://arxiv.org/abs/1402.5722), background on binary measurement anticommutators.
