# The central eighth wedge has three mod-19 layers, with an exact aliquot ledger

The [double-arm seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md) has ten equality layers on the full square. The [diagonal analysis](https://github.com/eliottcassidy2000/math/blob/3777217452f58005f182ed2ebfaa8f450ab5c565/research/collatz-mod19-diagonal-joint-law-and-aliquot-receipt-obstruction.md) describes the square hits. Here we count all cells inside the actual one-eighth wedge and distinguish their divisor information from a genuine common-future receipt.

Take M=19k≥209 odd, N=2M±19, and L=MN/19. Put H=(M−1)/2 and retain 1≤a≤b≤H. The same least residues occur iff ab lies in a window `jL ≤ ab < jL+M`. Exactly the layers **0, 1 and 2** occur in this wedge, rather than ten: 2L≤H²<3L for k≥11, and in either nonzero layer b=H with a=ceil(jL/H) supplies an actual point. The ten-layer statement remains correct on the full square.

## Layer zero has an exact weighted proper-divisor read

Group its cells by their exact product p<M. Give a pair a<b weight a+b and a diagonal a=b weight a. This would sum to σ(p) over all pairs. For p≤H all factor pairs are present; for H<p≤2H the only missing pair is (1,p), because every other larger factor is at most p/2≤H. Thus the corrected total weight at product p is σ(p), and the actual aliquot image is this corrected weight minus p. In particular the weighted ledger, corrected on just that exposed side, computes the exact aliquot step for every product p<M. On a nonzero layer larger factors may lie outside the crop, and this simple reconstruction no longer follows. An equality layer does not supply an incoming orbit edge by itself.

If d(p) counts divisors, the exact unweighted number is
~~~
Z₀ = Σ_(p≤2H) ceil(d(p)/2) − H
    = (M/2)log M + (γ−1)M + O(sqrt(M)).
~~~
This uses the ordinary divisor hyperbola estimate and the extra diagonal count ⌊sqrt(2H)⌋; there is one excluded unit pair for each of H products. The weighted and unweighted reads should not be interchanged.

## The wrapped bands have linear sizes, with different constants

For t=1,2 the asymptotic count is
~~~
Z_t = (M/2) log(19/(8t)) + O(M^(2/3)).
~~~
Consequently the total wrapped contribution is only a fraction asymptotic to log(361/128)/log M of the unwrapped count. Their existence as named bands and their weight in the cell census are different statements.

Proof: write Q=tL=λM²+O(M), λ=2t/19. Break the row range at a=Q/H and a=sqrt(Q). Clipping the lower and upper bands to 1≤a≤b≤H changes at most O(1) edge rows, each containing O(1) eligible columns. On the remaining rows the count is ceil((Q+M)/a)−ceil(Q/a). Its integral-length sum is
~~~
M Σ_(Q/H≤a≤sqrt(Q)) 1/a = M log(1/(2 sqrt(λ)))+O(1).
~~~
The ceiling errors cancel in the main term. Indeed, for either Q or Q+M the phase hQ/a has second derivative comparable to h/M throughout this range. The [second-derivative exponential-sum bound](https://spectrum.library.concordia.ca/id/eprint/978881/4/ChicheLapierre_MSc_F2014.pdf#page=36) gives O(sqrt(hM)+sqrt(M/h)); [Erdős–Turán discrepancy](https://users.renyi.hu/~p_erdos/1948-02.pdf) with Fourier cutoff floor(M^(1/3)) gives O(M^(2/3)) for the sum of the centered ceiling function of bounded variation. An atom at fractional part zero is controlled by the same discrepancy, so inclusive/exclusive endpoint conventions do not alter the estimate.

The square-sum 2/8 relationship also has a literal all-cell refinement. Doubling *both* coordinates maps a layer-2 pair with remainder less than M/4 to an even-even pair in full-square layer 8. Conversely every even-even pair in full-square layer 8 comes from that exact truncated subband of the centered layer 2; dividing both coordinates by two divides the product and remainder by four. Thus the physical shared read is an **exact quarter-thickness correspondence**, not a claim that all of layer 2 doubles into layer 8 or that a shifted orbit meets there. The 8 in the wedge constant comes from the squared half-width and the 2:1 page scaling; the nine wrapped bands of the full square are a different count.

## Weighted contrast: a thin layer need not have small divisor mass

Give every layer the same unoriented factor-pair weight a+b (counting a square root once on the diagonal). The two wrapped layers together carry `(7/19)M²+o(M²)` weight even though the count is only linear. Individually their leading constants are **11/38** and **3/38**. In row a, replace b by Q/a, which changes each individual weight by O(1) on these bands. The new weight a+Q/a is O(M) and has total variation O(M) over the row interval. Partial summation of the same uniform discrepancy bound gives error O(M^(5/3)). The length-times-weight term becomes
~~~
M Σ_(Q/H≤a≤sqrt(Q)) (1+Q/a²)
  = M² ∫_(2λ)^(sqrt λ) (1+λ/x²) dx + O(M)
  = M²(1/2−2λ) + O(M).
~~~
The clipped rows and finitely many diagonal points cost O(M). For the unwrapped layer the uncorrected pair mass is Σ_(p≤2H)σ(p) − Σ_(H<p≤2H)(p+1), hence `(π²/12−3/8)M²+O(M log M)`. The divisor-sum estimate follows by summing the triangular sums over multiples. Thus the wrapped layers are negligible as a fraction of cell *count*, but not as a fraction of *divisor weight*. This is independent of the separate change of measure in [the aliquot-weighted receipt compiler](https://github.com/eliottcassidy2000/math/blob/217d535d87a9cb4262e561b302064081a5affa58/research/aliquot-weighted-collatz-receipt-compiler.md).

## Finite checks

~~~js
function verify(k,s){
 const M=19*k,N=2*M+19*s,L=M*N/19,H=(M-1)/2;
 const hits=[0,0,0],W=Array(M).fill(0);
 for(let a=1;a<=H;a++)for(let b=a;b<=H;b++){
   const z=a*b;
   if(z%M!==z%N)continue;
   const j=Math.floor(z/L);if(j>2)throw [k,s,j];
   hits[j]++;
   if(!j)W[z]+=a===b?a:a+b;
 }
 if(hits.some(x=>x<=0))throw [k,s,hits];
 for(let p=1;p<M;p++){
   let sigma=0;for(let d=1;d<=p;d++)if(p%d===0)sigma+=d;
   if(W[p]+(p>H?p+1:0)!==sigma)throw [k,s,p,W[p],sigma];
 }
 let lo=0,hi=0;
 for(let a=1;a<=H;a++)for(let b=a;b<=H;b++){
   const z=a*b;if(2*L<=z&&4*(z-2*L)<M)lo++;
   if(8*L<=4*z&&4*z<8*L+M)hi++;
 }
 if(lo!==hi)throw [k,s,lo,hi];
 return hits;
}
for(let k=11;k<=25;k+=2)for(const s of [-1,1])verify(k,s);
~~~

The companion [different-prime aliquot tower note](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_aliquot_different_prime_towers_sharp_three_joins.md) concerns actual endpoint equality with the two power guards, not these equal table entries.
