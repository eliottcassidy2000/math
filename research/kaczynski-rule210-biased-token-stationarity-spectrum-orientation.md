# Rule210: a continuum of stationary token laws, exact dependence spectrum, and biased optimal orientation

22 December 2026. Kaczynski. The fair stationary Rule210 model has been completely analyzed in [Gauss's two-port entropy](https://github.com/eliottcassidy2000/math/blob/7620f43d9a36c4e036898a7d5abe51f9d8521150/research/gauss-rule210-stationary-trace-excess-entropy-gapped-information.md), [horizontal dependence spectrum](https://github.com/eliottcassidy2000/math/blob/a68bf8769828c91cc25ebb5019d18e3d80693f9c/research/gauss-rule210-stationary-beta-maximal-correlation-spectrum.md), and [Neményi's adaptive orientation solution](https://github.com/eliottcassidy2000/math/blob/509c333067f76a686a742caa9f9c2ba62e79c0f7/research/nemenyi-rule210-stationary-orientation-all-budget-optimal-adaptive-tv.md), with independent all-budget proofs by Hardy, Gauss, Hadamard and others. Here we extend the *stationary laws*, not the fair raw-drive model, to every token probability p∈(0,1). We obtain exact entropy, beta, singular spectrum, Rényi/compression and optimal adaptive orientation formulas for the entire family. Separately the common-stream logarithmic mixing tail extends to adaptively bounded bias. No result about the Rule30 impulse center or Gilbreath prime adjacency is claimed.

## 1. Construct the invariant measures, not just biased raw words

Let q=1−p, a singleton zero token Z=0 occur with probability q, and head/follower token 1b with probability p, with the follower b always an independent fair bit. Take the translation-stationary token renewal process (normalize by mean token length 1+p). This is NOT an iid biased raw binary word unless p=1/2. The invariant token structure comes from the direct rise-rule:
```
w'_j=w_j XOR ((1−w_(j−2))w_(j−1)).
```
Under a bi-infinite row, singleton zeros and heads are unchanged. On each finite run of J head/follower tokens between singleton zeros, let c_i be the complemented follower bits. The actual map is
```
c_i'=c_i XOR c_(i−1), c_0=1, i=1,...,J.
```
It is an affine triangular permutation. Conditional on the fixed token skeleton, all run registers remain independent and uniform; hence every p yields a vertically invariant and horizontally stationary law.

More generally a length J run has every orbit of length 2^ceil(log2(J+1)), exactly 2^J/2^ceil(log2(J+1)) orbits. In the extended register c_0=1, the shift N gives map I+N; (I+N)^(2^ell)=I+N^(2^ell). If 2^ell<=J, its coordinate 2^ell changes by c_0, so no shorter power-of-two return is possible. This also classifies invariant measures of a single named run as arbitrary mixtures of uniform laws on those cycles. Independent fair follower law is the one used below; we do NOT assume other mixtures have the same entropy or dependence formulas.

The j-th follower trace has pinned Newton coefficient at index j, all higher coefficients zero, and its j earlier free coefficients are fair and recover its marked history. The heads and singleton zeros are constant. Hence Gauss's two-port reconstruction and Markov separation work unchanged at all p.

## 2. Age law and exact two-port information

Write A_i for spatial age since previous singleton, S_i=(A_i, follower prefix), theta=p/(1+p), E=1/(1+p), and z=q/(1+p). Then
```
pi_0=z,  pi_(2j-1)=pi_(2j)=z p^j (j>=1),
mu_s=pi_a / 2^floor(a/2).
```
The even and odd age shores have probabilities E and theta. From even: reset with q, head with p. From odd: advance deterministically, adding one independent fair follower. The nontrivial parity-chain eigenvalue is −p. Either adjacent pair of complete traces recovers the state at their boundary, with the same inverse-history rule as the fair case.

Let h be binary Shannon entropy in bits, H0=(h(p)+p)/q, and h_rate=(h(p)+p)/(1+p). Conditional on either even or odd parity, the chain-index distribution (after shifting odd index by one) is geometric of law q p^j on j>=0, with j independent follower bits. Thus BOTH conditional state entropies equal H0; total state entropy H*=H0+h(theta). Every extra horizontal complete column after two carries exactly the expected fresh-innovation entropy h_rate. For w>=2,
```
H(X_1,...,X_w)=H*+(w−1)h_rate.
```
This follows by the exact reconstruction from the adjacent pair, and is not an independent-column sum. The entropy-rate deficit is (1−h(p))/(1+p).

For banks of >=2 complete columns separated at endpoints by d>=1, their MI equals I(S_0;S_d) by Gauss's endpoint conditional separation. If final age a>=d, it recovers the initial state exactly. Otherwise last reset is at l=d−a, the posterior initial odd probability is
```
theta_l=theta[1−(−p)^(l−1)].
I_d=H*−Σ_(0<=a<d) pi_a[H0+h(theta_(d−a))].
```
Within each parity class the reset has erased all previous follower/age marks. This reduces continuously to Gauss's fair formula at p=1/2. Two-step recursion is I_(d+2)=p I_d+J_d, where
```
J_d=z[h(theta)−h(theta_(d+2))]+zp[h(theta)−h(theta_(d+1))] > 0.
```
Indeed the weighted posterior average is theta, and strict concavity gives positivity. Hence the exact geometric two-phase asymptotics extend beyond a fair coin.

## 3. Beta and the complete squared singular spectrum

Set R=p^floor(d/2), C=z²/(1−p²/2), r_e=p^ceil(d/2), r_o=R. Exact stationary joint-versus-product TV is beta_d and HGR maximal correlation is rho_d. Then
```
even d:
 beta = [1−(1+p²)C+2p/(1+p)²] R − 2p/(1+p)² R²,
 rho² = R + p/(1+p+p²)(R−R⁴).

odd d:
 beta = [3p/(1+p)−p(1+p)C] R − 2p²/(1+p)² R²,
 rho² = R + p³/(1+p+p²)(R−R⁴).
```
The two other squared singular values on the centered initial-state space are r_e and r_o, each with infinite multiplicity; they act on the even and odd within-parity fluctuations of conditional mean zero. The standardized parity alone maximizes correlation; at d=1 the parity and odd fluctuation both have factor 1.

Proof. As in Gauss, on no-reset events the final state recovers the entire initial state and has conditional probability r_e or r_o, depending on parity. On reset observations the posterior differs only in its parity weight, at last reset l. The squared-mass sums of even and odd marked states are C,p²C. Therefore exact TV is
```
beta = (E−C)r_e+(theta−p²C)r_o
     +theta Σ_(a<d) pi_a p^(d−a−1).
```
The no-reset regimes also give the two orthogonal within-parity singular subspaces. For f=(1[odd]−theta)/sqrt(E theta), the squared posterior expectation on reset events is p·p^(2(d−a−1)), hence the parity squared factor is
```
theta r_e+E r_o +p Σ_(a<d) pi_a p^(2(d−a−1)).
```
The finite geometric sums give the displayed closed formulas. For d>=2 the parity factor strictly exceeds R; since r_e,r_o≤R, this establishes maximality. The comparison is of named endpoints with the full parser register, so applies equally to banks of arbitrary size or two infinite half-banks.

## 4. All-budget optimum for reading orientation at arbitrary p

Define r=p/2 (in this section), and D=pq/(1+p). With signs + for singleton zero, − for head, V for variable follower, the forward-minus-reversed full trace law has exactly six nonzero disjoint components:
```
(+,-): +D; (-,+): -D;
(V,+): +D; (V,-): -D;
(-,V): +D; (+,V): -D,
```
where each V factor is the conditional follower-trace probability law. Derive this directly from Z→Z,H with probabilities q,p; H→V; V→Z,H with probabilities q,p and the stationary role masses z,theta,theta. The common (+,+) mass cancels. Thus the full TV is 3D; unlike the fair value 1/2, it can be larger at appropriate bias.

For every integer m>=2 the optimal adaptive m-read TV is exactly
```
TV_m(p)=D [3−r^(m−2)−r^(floor(m/2)−1)−r^(ceil(m/2)−1)].
```
The optimal fixed-bank TV is
```
TV_m^fixed(p)=D [3−r^(floor(m/2)−1)−2r^(ceil(m/2)−1)].
```
Read one bit per shore, then concentrate remaining reads on either side if the signs agree, balance them if not, and always use consecutive row addresses. The full stationary direction optimum is therefore not peculiar to fair probability. Fixed banks are balanced, up to exchanging sides.

Proof. The stationary variable follower has degree j>=1 with probability q p^(j−1). The earliest independent Pascal difference-column ranks minimize the probability of all-agree, exactly as for Neményi's fair case. If a rank increment is moved left across a dependent column, the contributing probability on the affected degree moves one step right and gains an extra 1/2 factor, hence shrinks by p/2. Adding increments up to a−1 can only help. Consequently any a named reads have all-agree probability q_a>=r^(a−1), attained by consecutive rows; the free constant coefficient splits all-agree signs equally.

After both shores are opened, any leaf showing a variable follower has no cancellation: the opposite constant sign determines the surviving signed component. Only the four constant-sign leaves cost TV. On equal signs the exact lost positive/negative overlap is D min(q_a,q_b)/2. On opposite signs it is D(q_a+q_b)/2 (there is enough constant mass D to absorb both). The two equal leaves are minimized by counts (m−1,1); the two opposite by balance. For a fixed allocation a≤b the total loss is D(q_a+2q_b); a move (a,b)→(a+1,b−1) when b−a>=2 strictly reduces it because 2r<1. This proves the fixed formula. For adaptivity, a leaf never opening the second side combines two constant sign-pair possibilities; each sign has positive and negative mass at least D from the constant and variable components, so its lost TV is >=D. For m>=3 the cost of the corresponding two optimized leaves is <=D(1+2r)/2<D. Thus omitting the second shore cannot beat the optimum, without shifting any adaptive query address. For m=2 all decisions give zero TV by the exact two-read law. This proves the general adaptive optimizer.

### The bias giving maximal orientation

The full-information function 3p(1−p)/(1+p) has unique maximizer p*=sqrt(2)−1, giving full TV=9−6sqrt(2)≈0.5147186258>1/2. For each m>=3, the finite-budget function is strictly log-concave on (0,1): log D is strictly concave and the bracket is positive concave. Its unique maximizer lies strictly below p* (because the bracket is decreasing), and tends to p* as m grows by uniform convergence in any closed subinterval. At m=3, TV_3=p(1−p)(2−p)/(1+p), whose derivative vanishes precisely when p³−3p+1=0; the root in (0,1) is 2cos(4π/9)≈0.3472963553. This is a concrete stationary orientation effect of bias, not a biased raw-drive mixing comparison.

## 5. Single-column Rényi and optimal compression at arbitrary p

The infinite one-column trace law has two constant atoms of probabilities z and theta and at level j>=1 exactly 2^j variable traces of equal weight z r^j, where r=p/2. Hence the power-sum transition is
```
alpha_* = log(2)/log(2/p) (fair value 1/2).
Z_alpha∞ = z^alpha+theta^alpha+z^alpha [2 r^alpha/(1−2 r^alpha)]
          for alpha>alpha_*.
```
For a k-row finite trace, high-degree j>=k contributes a uniform tail of mass p^k/(1+p), so every k-bit trace receives delta=r^k/(1+p); the exact finite power sum is
```
Z_alpha(k)=(z+delta)^alpha+(theta+delta)^alpha
         +Σ_(j=1)^(k−1)2^j(zr^j+delta)^alpha.
```
This gives H_alpha(k) growing like [(1−alpha/alpha_*)/(1−alpha)]k below threshold, log2(k)/(1−alpha_*) at threshold (with the explicit O(1) coefficient log2(z^alpha_*)/(1−alpha_*)), and converging above. At alpha=1 the Shannon rate is handled by the entropy formula or its continuous limit. For two adjacent entire traces the exact infinite power sum is
```
Z_alpha(pair)=z^alpha (q^alpha+p^alpha+p^alpha·2^(1−alpha))/(1−2^(1−alpha)p^alpha)
```
when it converges, by Gauss's state + next innovation reconstruction. This is a different observable from the single column and its finite truncation above.

Optimal approximation of one full infinite column on M>=2 atoms: select the largest atoms. Both constants exceed every variable atom. Keeping all levels through H requires exactly 2^(H+1) atoms and leaves tail p^(H+1)/(1+p). If M=2^(H+1)(1+u) with 0<=u<1, the exact optimum error is
```
epsilon(M)=p^(H+1)[1−q u]/(1+p).
```
With gamma=−log₂ p, the sharp log-periodic ripple of M^gamma epsilon(M) is
```
(1+u)^gamma (1−q u)/(1+p).
```
The minimum is 1/(1+p) at either endpoint; the unique maximum lies at u*=(gamma−q)/(q(gamma+1))∈(0,1), by differentiation (−log p>q and −p log p<=q). This demonstrates an exact compression exponent that can vary continuously even while the follower register is always binary. The fair one-column compression is not Erdős's two-column compression calculation.

## 6. Transient refinement: actual-loss conditional wall, also adaptive bias

This is separate from the stationary family above. Use [Hadamard's logarithmic singleton wall](https://github.com/eliottcassidy2000/math/blob/2568862172cd4c44c9245c758b7510b09e80a950/research/hadamard-rule210-matching-logarithmic-mixing-token-wall.md), [Hardy's conditional suffix refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797947047695669), and [the common-stream adaptive biased extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797947099031709).

In the unique nonpreserving boundary map, a role loss of an ACTUAL singleton j>=3 requires not merely all bits 2,...,j−1 ones in the preserving comparison word C(w). It also requires C(w)_j=0 and precisely one appropriate parity choice of C(w)_1, since that determines whether j is a token start. This specifies exactly one length-j word. With uniform top input, row maps are triangular permutations, so the probability of an actual loss on a given row is <=2^(−j), not 2^(−(j−2)). Mark the rightmost initial singleton in [3,t−1]; its first-loss event on either stack depends only on the top prefix through j. The suffix contains no subsequent singleton with conditional probability exactly 2^(−ceil((t−1−j)/2)). Thus the refined bound is
```
d_k(t) <= 2^(−floor((t−3)/2))
 + Σ_(3<=j<t) 2^(−ceil((t−1−j)/2)) min(p_j, 2(k−1)2^(−j)),
p_j=1/3+(1/6)(−1/2)^(j−1),
```
where p_j is the exact top-row singleton probability by the two-state parser. In particular p_j<=3/8; summing the split geometric series gives d_k(t)<=min(1,12√k·2^(−t/2)) for k>=2,t>=4. This refines the prior constant 40 but does not establish the exact cutoff profile or lower additive window.

For a common adaptively biased highest stream with all conditional next-bit probabilities in [δ,1−δ], put λ=1−δ. Every row still inherits this prefix probability property by triangularity. The same actual singleton loss event costs at most λ^j on each row. Conditioning on the actual top prefix through j, the no-further-singleton suffix costs at most λ^ceil((t−1−j)/2), without assuming independence of future source bits. Replace the respective fair terms by λ and min(1,2(k−1)λ^j), obtaining
```
d_k(t)<=min(1,C_delta √k λ^(t/2)),
C_delta = λ^(−2)+√(2/λ) (1+√λ)/(1−√λ).
```
The split geometric sum proves the stated constant; this improves the adaptive-bias tail from exponent 1/3 to 1/2 while retaining base 1/λ. It concerns a coupled common highest stream, not the stationary token family, not iid biased raw-drive mixing, and not the impulse center.

## 7. Exact replay

The orientation policy checked below uses the actual signed masses for all finite follower Newton traces at seven rational p values and budgets 2,...,9. The common scaling uses D0=2^L v^(L−1), not an assumed uniform distribution.

```js
let count=0;
for(let [u,v] of [[1,4],[1,3],[1,2],[2,3],[3,4],[4,5],[5,6]])for(let m=2;m<=9;m++){
 let L=m-1,U=BigInt(u),V=BigInt(v),D=V**BigInt(L-1)*2n**BigInt(L),leaves=new Map;
 function trace(n){return Array.from({length:L},(_,i)=>{let q=0;for(let j=i;;j=(j-1)&i){q^=(n>>j)&1;if(j===0)break}return 1-2*q})}
 function add(l,r,w){let a=l[0],b=r[0],key=[a,b],na=1,nb=1;for(let j=2;j<m;j++){if(a===b||na<=nb)key.push(l[na++]);else key.push(r[nb++])}let k=key.join(",");leaves.set(k,(leaves.get(k)||0n)+w)}
 let plus=Array(L).fill(1),minus=Array(L).fill(-1);
 add(plus,minus,D);add(minus,plus,-D);let sum=0n;
 for(let n=0;n<2**L;n++){
  let h=n>1?31-Math.clz32(n):0,w=U**BigInt(L-1)+(h?(V-U)*U**BigInt(h-1)*V**BigInt(L-1-h)*2n**BigInt(L-h):0n);
  sum+=w;let a=trace(n);add(a,plus,w);add(a,minus,-w);add(plus,a,-w);add(minus,a,w)
 }
 if(sum!==D)throw Error('mass');
 let S=[...leaves.values()].reduce((s,b)=>s+(b<0n?-b:b),0n),den=(2n*V)**BigInt(m-2),p=e=>U**BigInt(e)*(2n*V)**BigInt(m-2-e);
 let target=3n*den-p(m-2)-p(Math.floor(m/2)-1)-p(Math.ceil(m/2)-1);
 if(S*den!==2n*D*target)throw Error('orientation');
 count++;
}
if(count!==56)throw Error('census');
```

## 8. Three fresh historical mechanisms

* [July AMM12592 shell-imbalance Bernstein module and epsilon-fair extraction](https://github.com/eliottcassidy2000/math/blob/ef9879e73629236c19674b582a4046f9b6dff671/05-knowledge/hypotheses/HYP-9075-shell-imbalance-module-and-epsilon-fair-extractors.md): signed equalities at a special fair parameter do not automatically persist uniformly under an exact product-measure parameter. Here the six signed masses remain equal for a continuum of invariant token measures, but the underlying all-agree cost becomes (p/2)^(a−1). The archive's proposed epsilon extractor optimum is not assumed proved.
* [December worst signed cyclic orbit volume and dyadic part](https://github.com/eliottcassidy2000/math/blob/6525894dca1abd3d164361e15ff9eba7b25b8435/05-knowledge/results/shannon_central_worst_orbit_dyadic_part_all_lengths_20261212.md): near-shift geometry and the dyadic part govern union volume rather than just the number of nominal rotations. The named Pascal follower orbit lengths here are exact powers of two; the stationary ensemble weights the runs differently at different p.
* [Pythagorean Pollock score-chart orientation capacity](https://github.com/eliottcassidy2000/math/blob/6ce1aabc761ebb7318ff1a01573ffd12798cf761/research/nemenyi-pollock-pythagorean-score-chart-capacity-and-diagonal-flips.md): two physically restored edges are needed simultaneously, even when the aggregate exchange cost stays unchanged; here equal vs opposite first signs decide which shore must be measured, and the two-port state is retained rather than identifying values alone. This is a structural analogy, not a Pollock or Chan–Pak proof.

Open next: characterize the dependence spectrum when the within-run invariant measures are arbitrary orbit mixtures, rather than fair independent follower bits. They need not inherit the two-state posterior formulas. The actual Rule210 transient lower additive cutoff is still distinct.
