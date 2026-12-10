# A uniform Haar law for the fixed-total Pollock local product

Fix A>0. Let n be uniform on any interval of X consecutive integers and put V=6n+S. Assume |S|+max|V|≤X^A, and omit the at most three exact-ray values where Δ=(V−S³)(9V−S³)(25V−S³)=0. Write P_X=∏_{p>5} α_p(S,V) for the resulting empirical local product. For each p>5 let U_p be independent Haar on Z_p and set M_S=∏_{p>5} α_p(S,U_p). Then

    W₂(law(P_X), law(M_S)) ≪_A 1/(log X √log log X).

Here W₂ is the infimum of the root-mean-square difference over couplings. The Haar product is positive almost surely and in L², has mean exactly 1, and has second moment ∏_{p>5} (1+Var_p α_p(S,U_p)), absolutely convergent uniformly in S. In particular the empirical mean is 1+O_A(1/(log X √log log X)), even if S is allowed to vary with the window and its prime factors are adversarial. The same error bounds the difference of second moments. The law varies continuously with S in the product of the Z_p, p>5; along any profinitely convergent sequence of totals use that limiting S. This applies to contiguous target windows inside or across the near-balanced shell threshold, not to the sparse subset selected by representability or by one quadratic shell. There is no assertion about the count of integer representations. Only the p>5 local product is being averaged.

## Local estimates, including three digits rather than one

Write A_{p,r}(S,V) for the normalized count modulo p^r, α_p for its limit. Averaging A_{p,r} over V modulo p^r gives exactly 1, since all p^(4r) ordered source tuples with prescribed sum contribute once. The same holds for α_p by uniform convergence. This argument works equally in n since 6 is invertible. The [exact fixed-total recursions](https://github.com/eliottcassidy2000/math/blob/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883/05-knowledge/results/pollock_five_fixed_total_all_local_and_density_20261210.md) and [singular-fiber counts](https://github.com/eliottcassidy2000/math/blob/0f094c40da57ecfe28a0c9e903d20138d9513166/05-knowledge/results/cauchy_pollock_singular_fibers_sharp_local_product_20261210.md) give uniform estimates. In the following, E_p is the set of V with Δ=0 mod p (at most three residues), and all implied constants are absolute:

    |α_p−1| ≪ p^(−3/2) + p^−1 1_{E_p};
    |α_p−A_{p,3}| ≪ p^−2 1_{E_p};
    |α_p−A_{p,r}| ≪ p^(−floor(r/3)) for r≥1.

For the middle estimate, away from E_p every residue solution is smooth and the density is already exact. At unit S the only singular correction carries a factor p^-2 and both the finite quadratic count at level one and its limit are bounded. At p|S, the sole cubic descent costs p^-1, and level three already includes that term with the remaining factor A_{p,0}=1. The remaining limit differs from 1 by O(p^-1). For the last estimate each branch of the recurrence costs at least p^-1 for three removed digits (quadratic portions cost p^-2 for two); at most one transition from the single cubic chain into at most 16 quadratic branches occurs. The finitely many possible terminal phases have bounded normalized mass, and reaching a terminal phase at depth within two of r imposes at least floor(r/3) powers of p. In particular all three estimates use absolute constants, not constants depending on p. One digit would miss the p^-1 contribution at the cubic cone.

Let δ_p=A_{p,3}−1. Its full-period mean is exactly zero. Both δ_p and α_p−1 have Haar second moment O(p^-3) from the first two estimates and the at-most-three exceptional residues. For the Haar product, independent mean-one factors make the second moment of a finite product the product of the local second moments. For cutoffs Y<Z the squared L² difference is exactly E M_{S,Y}² times (∏_{Y<p≤Z} E α_p²−1), hence O(Σ_{p>Y}p^-3) = O(1/(Y² log Y)) by Chebyshev's prime-count bound and partial summation. This proves L² convergence. Positivity follows by convergence almost surely of the sum of independent centered α_p−1 (summable variances), together with a.s. summability of the squared terms. Every individual factor is positive by the smooth chart. Finite local products have continuous laws in S because uniform finite-level approximations are locally constant; the Haar L² tail is uniform.

## A log-tail bound on actual integer windows

Let Y be a small constant times log X, and Z=X^(1/12). First use the untrimmed n interval in all estimates of periodic quantities. Omitting the exact-ray points changes the normalization at most by a factor 1+O(X^-1) for nonnegative estimates.

For Y<p≤Z,
    log α_p = δ_p + O(p^−3 + p^−2 1_{E_p}).
This uses log(1+t)=t+O(t²) and the three-digit estimate. The interval probability of E_p is O(1/p+1/X). By the triangle inequality in L² the total error is O(Y^-3/2), using sums over integers and Z≤X.

For centered δ_p the product δ_p δ_q, p≠q, has complete-period mean zero by CRT and period p³q³. For any periodic bounded f of period m, the interval average differs from its period average by at most 2m||f||∞/X, since only the last partial period matters. Here ||δ_p||∞≪1/p. Thus the sum of off-diagonal errors is O(X^-1(Σ_{p≤Z}p²)²)=O(Z⁶/X), and on the diagonal the error is O(Z²/X) after summing the p³-period bounds. The complete-period diagonal sum is O(1/(Y² log Y)). This gives

    || Σ_{Y<p≤Z} log α_p ||_{L²(n)} ≪ 1/(Y√log Y).

Above Z use the first uniform local bound and the fact that the number of prime divisors of nonzero Δ above Z is ≤log|Δ|/log Z. Since |Δ|≤C X^(9A), the remaining log-tail has pointwise bound O_A(Z^-1/2). In particular the actual integer-window log-tail is O_A(1/(Y√log Y)) in L², the same cutoff order as the Haar comparison. This step averages over ordinary targets, not over representation counts.

## Weight the tail before exponentiating

For 5<p≤Y set r_p=3 ceil(3 log Y/log p) and replace α_p by A_{p,r_p}. Uniform positive lower bounds follow for both from the fixed-total smooth chart. The log of the product changes by O(π(Y)Y^-3)=O(Y^-2), by the last local estimate. The periodic product has period Q=∏_{5<p≤Y}p^{r_p}, with log Q≤12π(Y)log Y≪Y. Choose the absolute constant in Y small so that Q≤X^(1/4). The residue law in the n interval, after trimming, differs in total variation from uniform mod Q by O(Q/X). Couple the two periodic products exactly except on this probability. The uniform Q law gives independent local residues.

Let G be this finite-level prefix. Its pointwise maximum is O((log Y)^6): for every p the first-order coefficient is at most 6+χ_p(5), apply [Mertens in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), then use the uniform finite-level replacement. On the other hand its complete-period second moment E_Q G² is bounded absolutely, by local mean one, O(p^-3) variances for α_p, and the uniform multiplicative replacement of α_p by A_{p,r_p}.

We retain the stronger, weighted estimate ||G Σ_{p>Y} log α_p||₂ ≪_A 1/(Y√log Y). Indeed redo the preceding periodic calculation with weight G². In the middle range each period gains the factor Q; by CRT each complete-period mean factors off E_Q G² because p,q>Y. The off-diagonal terms still vanish. The total incomplete-period error is now O((log Y)^12 Q Z⁶/X), negligible because Q≤X^(1/4) and Z⁶=X^(1/2). The analogous diagonal error is O((log Y)^12 Q Z²/X). For the Taylor error from E_p, the weighted interval mean of G² 1_{E_p} is O(1/p) uniformly for p≤Z: the complete mean is O(1/p) and the discrepancy O((log Y)^12 Qp/X) is smaller than 1/p. Also E_interval G²=O(1), so the pointwise tail above Z and the uniform finite-level replacement cost the same orders in the weighted norm. As before the omission of ≤3 exact-ray points does not hurt those squared bounds.

The log-tail on the trimmed interval is uniformly O_A(1), even before averaging: bound the sum of the generic p^-3/2 terms directly, and the sum of the p^-1 exceptional terms by log|Δ|/(Y log Y). Therefore |P_X−G| is at most a constant times G times the absolute log difference. The weighted estimate proves the root-mean-square comparison at order 1/(Y√log Y), without paying a factor (log Y)^6. The CRT coupling between G and its Haar-prefix version costs at most O((log Y)^6√(Q/X)) in root mean square. Under Haar the local finite-level replacement costs O(Y^-2) in L² by its uniform relative bound and the bounded prefix second moment; the infinite tail costs O(1/(Y√log Y)) directly from independent second moments. Combining proves the stated W₂ rate. Cauchy–Schwarz with the same coupling transfers the second moment at that rate.

For context, this is a finite-window counterpart of the general mean-singular-series viewpoint in [Gallagher](https://www.cambridge.org/core/journals/mathematika/article/on-the-distribution-of-primes-in-short-intervals/DCE557AC8750333E68426FCEEC11858C), but the theorem here uses explicit cubic lifts, and a different, single-target sampling law. The seminar's zero-work results were a useful contrast: changing the sampling can bias prime marks, while the mean-one identity here relies on uniform targets. Fermat's example where a finite matcher fails to lift suggested retaining three digits when quantifying what a finite Pollock local count actually misses.

## Three archive transfers

- [July distant-speed phase-residue reduction](https://github.com/eliottcassidy2000/math/commit/47ce2eb8371494d80ae9a96a097e4d85cafa3026): distinguish the size of a perturbation from its finite phase. Here δ_p is a small but exactly periodic function, and centered pair phases cancel under CRT.
- [October derived arc-space truncation](https://github.com/eliottcassidy2000/math/commit/4b5352ce1cedf8b2a8f9043be284f5fe9a): a designed truncation can reproduce the whole low-order profile, not just the leading statistic. The cubic cone selects three, rather than one or two, local digits.
- [November invertible root-change Haar law](https://github.com/eliottcassidy2000/math/commit/e07b077884dbac2d05c568b827f0cfc179637f71): compare a natural sampling law to independent local Haar factors, and keep the uniformity of the cutoff visible. Its unresolved Chan–Pak multiplicity law is not used as a premise here.

Replay for the finite mean and centered CRT identity (exact integer arithmetic):
```js
const mod=(x,q)=>(x%q+q)%q;
function census(q,S) {
 const c=Array.from({length:q},(_,i)=>i*i*i%q);
 const w=Array.from({length:q},()=>new Uint32Array(q)), out=new Float64Array(q);
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)w[(x+y)%q][(c[x]+c[y])%q]++;
 for(let d=0;d<q;d++)for(let e=0;e<q;e++){
  const s=c[mod(S-d-e,q)];
  for(let a=0;a<q;a++)if(w[d][a])for(let b=0;b<q;b++)if(w[e][b])
   out[(a+b+s)%q]+=w[d][a]*w[e][b];
 }
 return out;
}
const a=census(7,1),b=census(11,1),c=census(49,7);
for(const [q,v] of [[7,a],[11,b],[49,c]])
 if(v.reduce((x,y)=>x+y)!==q**4)throw Error(q);
let m=0;
for(let n=0;n<77;n++)m+=(a[(6*n+1)%7]-7**3)*(b[(6*n+1)%11]-11**3);
if(m!==0)throw Error(m);
```
