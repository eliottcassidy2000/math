# A subpolynomial-spaced independent apex grid in the growing-wheel model

This concerns **independent retention in the Granville–Banks random set**, with the sieve tail starting at an odd block, not actual primes. The [near-square-root apex grid](https://github.com/eliottcassidy2000/math/commit/de029fc3e6a1e01890cebe597a4ed5ffd73e398c) uses a sum of squared order-statistic bias bounds. In the interior of each sieve block we can instead compare to a homogeneous walk in *survivor-index space*. Its residue bias decays exponentially in the number of fresh retained points once that number exceeds a wheel-mixing scale. The approximation error introduced by freezing the retention probability is much smaller than the old one-spacing bias.

**Result.** In every dyadic rank band n<r≤2n, there is a deterministic subgrid of n^(1−o(1)) ranks whose normalized apices at depths r−1 can be jointly coupled to independent fair bits, with only finitely many disagreements across bands almost surely. The grid spacing is n^o(1). Only a vanishing fraction of the grid is deleted near expected ranks of physical sieve boundaries. No wheel label or high endpoint bit is asserted to transfer to the apex.

## The deterministic grid and its discarded ranks

Use notation from [Perez Ibarra–Flores Rodriguez](https://arxiv.org/html/2612.17568v1), §1.3. On each block the eligible sites form the periodic wheel of modulus Q, and independent success probabilities are C_Q/log x, where C_Q=Q/φ(Q). Above the even-prime cutoff every Q has exactly one factor 2. Let Qbar be the largest wheel modulus at physical positions up to 2n² (starting at the model's tail). Their Q=x^o(1) estimate implies Qbar=n^o(1). Choose P to be the least power of two at least 16 Qbar² log² n. It divides n for all large n. Put L=ceil(P log² n) and B=(L+1)Qbar.

Sample r=n+P,…,2n, except when r−P is within n^(3/4) of the expected number of retained points up to any physical sieve-block boundary not exceeding 2n². There are O(log n) such boundaries, so the deletion costs O(log n (n^(3/4)/P+1)) ranks, o(n/P). For large n all the sampled ranks have r−P≥n, and P,L,B are n^o(1).

Say a start at rank r−P is good if its retained site g_(r−P) is at most n² and the next B integer sites stay in its sieve block. This is known as soon as the start is exposed. Uniformly over the deterministic samples the probability of a bad start is exp(−n^c) for some c>0. Here is the bound:
- By periodicity, a dyadic block of length comparable to n² below n² contains length·φ(Q)/Q+O(Q) eligible sites. The mean count of retentions there is ≫n²/log n. Chernoff therefore excludes g_(r−P)>n² with exponentially small probability. Also g_(r−P)≥n, deterministically for large n.
- If the actual start lies within B sites of the next boundary, that boundary's actual count differs from r−P by at most B+O(1), regardless of how many of those sites survive. Its expected count is at distance at least n^(3/4) by the deletion rule. Chernoff gives exp(−c₀ sqrt(n)) when the mean is comparable to n; for means outside [n/2,4n] and r−P in [n,2n], the bound is stronger. Union over the O(log n) boundaries. These estimates also bound the event of *any* bad start in a band by a summable quantity.

## Within one block: freeze locally and mix on a finite cycle

At a good start g expose the next L eligible sites. They all fit within g+B since the spacing of consecutive sites of a fixed periodic wheel is at most Q. Compare their independent Bernoulli retentions to the homogeneous list with p=C_Q/log g. For each site x in this window,

    |q(x)−p| / p ≤ B / (g log g) ≤ B/n.

The Bernoulli relative entropy bound D(Ber(u)||Ber(p))≤(u−p)²/[p(1−p)] gives relative entropy O(L B²/n²)=n^(−2+o(1)) for the entire list. Pinsker and projection then bound the TV error of any function of the list by n^(−1+o(1)). In either list the probability of seeing fewer than P retentions in L sites is superpolynomially small, since every parameter is at least 1/log(2n²). Thus we may compare the actual next P-th success to the homogeneous next P-th success in an infinite periodic extension of this wheel, counting failure to hit within L as extra TV error. This comparison is conditional on the full revealed true past through g; independence of the unrevealed retentions is essential.

Under the homogeneous law the survivor-index jump is the sum of P iid geometric variables on {1,2,…}. The endpoint's mod-4 bit is a balanced binary function of its index modulo T=2φ(Q): advancing φ(Q) sites adds Q to its physical value and reverses that bit. For the geometric jump the squared Fourier magnitude at frequency 2πk/T is

    [1+2(1−p)(1−cos(2πk/T))/p²]^(−1).

For k≠0 this is at most exp(−c₁/T²) uniformly for p≤1/2, by the cosine bound and log(1+t)≥min(t/2,log 2). After P jumps, Plancherel and Cauchy–Schwarz bound the TV distance to a uniform index modulo T by sqrt(T) exp(−c₂P/T²). Since T≤2Qbar and P≥16Qbar² log² n, this error is superpolynomially small. Thus the actual mod-4 bit, conditional on any good start, differs from fair by at most n^(−1+o(1)). Note the difference between this argument on a short interior step and the physical concentration scale of the endpoint at total rank n.

## From the fresh bit to the apex and to a joint coupling

Write h_i=(g_i−1)/2 mod 2. For r≥2, the parity of the normalized apex at depth r−1 is the XOR of h_i over the submasks of r. The initial constant from subtracting 1 in the normalized gaps disappears after the first difference. Since r is a multiple of the dyadic P, every proper submask is at most r−P. Thus the bit at r is added to a function of the fully revealed past through rank r−P. Even when some prior grid ranks were skipped, this history includes their required bits.

Replace the parity output on a bad start by an auxiliary independent fair coin. Earlier retained samples, including their possible substitutions, are measurable in the history through rank r−P enriched by earlier auxiliary coins. Each new output bit therefore has conditional bias at most n^(−1+o(1)), even after conditioning only on earlier outputs and the past from earlier bands. Its relative entropy against fair is O(bias²). The entropy chain rule gives at most (n/P)n^(−2+o(1))=n^(−1+o(1)) per band, and Pinsker gives summable TV error along dyadic n. Conditional maximal couplings give independent fair blocks on an enlarged space. The bad-start bounds and Borel–Cantelli allow only finitely many unequal blocks for the true parity outputs. The [model's eventual cap](https://arxiv.org/html/2612.17568v1#S1) identifies those parity bits with the normalized apices after finitely many more indices.

This is a denser *subgrid*, not an assertion of fairness at every consecutive rank or at the deleted sieve boundaries. It does not approximate the true prime gap tape by its residues.

## Replay of the cycle estimate

The calculation below verifies the Parseval TV bound against direct cyclic convolution for 60 homogeneous choices. The asymptotic interior comparison and the boundary guard are proved above, not inferred from the check.

```js
function conv(a,b){const T=a.length,c=Array(T).fill(0);for(let i=0;i<T;i++)for(let j=0;j<T;j++)c[(i+j)%T]+=a[i]*b[j];return c;}
let cases=0;
for(const T of [2,4,6,12,20])for(const p of [.1,.25,.5])for(const P of [1,2,8,20]){
 const a=Array(T).fill(0);
 for(let j=1;j<=T;j++)a[j%T]=p*(1-p)**(j-1)/(1-(1-p)**T);
 let c=Array(T).fill(0);c[0]=1;
 for(let j=0;j<P;j++)c=conv(c,a);
 const tv=c.reduce((s,v)=>s+Math.abs(v-1/T),0)/2;
 let square=0;for(let z=1;z<T;z++)
   square+=(1+2*(1-p)*(1-Math.cos(2*Math.PI*z/T))/p**2)**(-P);
 if(tv>Math.sqrt(square)/2+1e-12)throw Error("Fourier bound");
 cases++;
}
if(cases!==60)throw Error("cases");
```
