# Named tree reconstruction: census cuts and a sharp thinning scale

Read [Gavin McCracken's linked draft and formalization](https://github.com/gavinMcCrackun/Root-Bit-Reconstruction-with-Asymmetric-Channels-on-d-ary-trees), in particular its bounded posterior score and conditional subtree merge. The claims here are independent consequences for **different experiments**: shuffled blocks and independently revealed leaf labels. They do not certify the draft's claimed curved boundary. Its conditional merge is the transferable mechanism; the new sparsity parameter is not one of the draft's two flip rates.

## A shuffled cut loses the named information, even with enormous bottom blocks

At depth n, partition the leaves into subtrees rooted at level k. Observe the **multiset** of complete bottom-block patterns, allowing each pattern to retain all its own internal labels, but forget which level-k ancestor it came from. Conditional on the kth-level configuration, the block experiments are independent and fall into exactly two laws, one per ancestor bit. After shuffling, their joint law depends on that configuration only through the number C_k of ones. Thus the root bit → C_k → multiset is a Markov chain and the new total variation is ≤TV(law(C_k|0),law(C_k|1)). This holds regardless of how n−k grows, including n−k≫k. For positive flip rates in the regime dλ²<1, where λ=1−p−q, the irreducible [Mossel–Peres census theorem](https://arxiv.org/abs/math/0107033) makes this vanish as k→∞. Making each anonymous block more powerful does not restore the missing upper-level addresses.

Even finite-depth Bayes decisions can differ. In a ternary tree of depth two take p=4/6, q=1/6. Group leaves by their three parents. The patterns of child-block counts (2,2,3) and (1,3,3) both have seven ones. For a concrete labeled configuration the likelihood numerators (given root 0, given root 1) over denominator 6¹² are (16890688,16983161) and (20507968,19463561), respectively. Their optimal fair-prior decisions are opposite. The sole count fiber exhibiting mixed decisions is seven; its 27 favored-root-one patterns give the exact accuracy gain 92473/161243136 over the census rule. The numerators follow by taking the product across the three branches: if A=4^j2^(3−j) and B=5^j1^(3−j) for a child-block count j, the two factors are 2A+4B and A+5B. This is a probability version of keeping the marked fiber, not just its cardinality.

## Independent thinning with positions retained

Fix d≥2 and strictly positive p,q with p+q<1. At level n independently reveal each leaf with probability ε_n, preserving positions. Put A=dλ². For A>1:
- If ε_n A^n→0 then the total variation vanishes.
- If liminf ε_n A^n>0 then the total variation is bounded away from zero.
These also apply along subsequences. In particular the sharp exponential scale of the **expected number of revealed leaves** is λ^(−2n). For A<1, sufficiently small **constant** reveal probability already kills reconstruction (even in parameters where the full labeled tree reconstructs). At A=1 the same estimate gives vanishing when n ε_n→0, not a claimed sharp critical law. This fits the classical robust-reconstruction distinction of [Janson–Mossel](https://arxiv.org/abs/math/0406447); here we keep the depth-dependent reveal rate and the exact limiting scale.

### Upper bound: the first mixed moment costs two variances

Use stationary prior π(1)=p/(p+q), standardized root score Ψ of mean zero and variance one, and v=E[(E[Ψ|evidence])²]. For binary states, TV between the conditional evidence laws is E|E[Ψ|evidence]|/(2√(π(0)π(1))); hence v and TV detect the same vanishing. Reversibility of the binary stationary channel makes a transmitted child posterior score equal to U=λ times its local posterior score. With respect to the product of the child evidence *marginals*, the U_i are independent, mean zero, bounded, and each has second moment λ²v. The density of their actual joint law and the posterior numerator are
```
 D = E_Ψ ∏_i(1+Ψ U_i),    N = E_Ψ[Ψ ∏_i(1+Ψ U_i)].
```
The new variance equals E[N²/D] under the independent product law. Positivity of both transition-matrix rows bounds each likelihood factor below by min_{x,y} P(x,y)/π(y)>0, so D≥c(p,q,d)>0. D−1 has multilinear degree at least two; N starts with ΣU_i. Expand 1/D=1−(D−1)+(D−1)²/D. Orthogonality of different multilinear supports gives E[N²]=Av+O(v²). Every surviving term of E[N²(D−1)] uses at least two indices each with exponent ≥2 (mean-zero kills all singleton exponents), so it is O(v²). Boundedness of the scores and E[(D−1)²]=O(v²) control the last term in the expansion. Therefore
```
 v_new ≤ A v + C v².
```
At unrevealed/revealed individual leaves v_0=ε_n. If A>1 and ε_n A^n→0, iterate after dividing by A^i: the factor spent in all n steps is at most exp(C' ε_n Σ_{i<n} A^i) as long as v_i≤2ε_n A^i, and this bound closes the bootstrap for large n. If A<1 choose v_0 small enough that A+Cv_0<1. At A=1 the same bootstrap uses n ε_n→0.

### Lower bound: sum over the marked common-ancestor shells

Let S be the sum of revealed standardized leaf bits (each erased position contributes zero). Then E[Ψ_root S]=ε_n d^n λ^n. Two distinct leaves with lowest common ancestor at depth h have correlation λ^(2(n−h)); there are (d−1)d^(2n−h−1) ordered pairs in that shell. Consequently
```
 E[S²]/E[Ψ_root S]² = 1/(ε_n A^n) + (1−1/d) Σ_{h=0}^{n−1} A^(−h).
```
Cauchy–Schwarz with the posterior forces v at least the reciprocal. This is the promised nonvanishing when A>1 and the signal scale is bounded away from zero. It also shows explicitly which second-moment weights the shared-ancestor labels are carrying.

## The singular edge q=0 has a different exponent

For q=0 with B=d(1−p)>1, root 1 emits only ones. Under root 0 the number Z_n of zero leaves is a Galton–Watson count with offspring Bin(d,1−p). With erasures, TV is exactly the probability under root 0 of seeing at least one zero:
```
 TV_n=1−E[(1−ε_n)^{Z_n}].
```
If ε_n B^n→c∈[0,∞), this tends to 1−E exp(−cW), where W=lim Z_n/B^n. If ε_n B^n→∞ it tends to survival probability. For the last assertion, bounded offspring implies W>0 on survival by the [Galton–Watson martingale theorem](https://doi.org/10.1214/aoms/1177699139); on extinction Z_n=0 eventually. The singular case uses λ^(−n) expected samples instead of λ^(−2n), and here even a count of the revealed zeros suffices. There is no contradiction with the positive-channel proof: its lower likelihood bound degenerates at q=0.

## Archive transfers

- [Named shared-edge tournament carry](https://github.com/eliottcassidy2000/math/commit/729eebd82): scalar score data do not decide the named observer's fiber. The ternary example above turns that observation into an explicit Bayes-error gap.
- [Gilbreath's Hall/treewidth readout](https://github.com/eliottcassidy2000/math/commit/b06b8ede5ec8bdcf8f8147871a726508aa580343) and [adaptive physical wrong-read spectrum](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md): unknown/missing and wrong observations are different experiments. Here masks are independent, observed and honest, not adversarial, and the conditional observation cut has an exact Markov factorization.
- [Mac-mini's ternary Collatz coalescence comparison](https://github.com/eliottcassidy2000/math/commit/8de8989efbf98028a27b699237ed16d14c6ccbca): expected branching or drift is not identification of a named orbit. The q=0 zero genealogy is literally a branching process; the positive-channel tree instead uses a squared signal and common-ancestor correlations. Neither supplies a Collatz crossing theorem.
- [The marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes tree gauge/A07 clocks from named recovery/B01. Keeping a posterior likelihood is an exact message; discarding a hierarchy level is a different operation from clipping or thinning the messages inside that level.
