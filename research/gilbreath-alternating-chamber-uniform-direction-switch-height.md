# Switching the direction of uniform later folds cannot erase the exponential cost

The [all-decreasing result](https://github.com/eliottcassidy2000/math/blob/b7de331d707bb84efc7dde0d1bffb1a26e230277/research/gilbreath-alternating-krawtchouk-integer-height-and-span.md) prescribes negative comparisons in every row after an alternating fold. It is possible to drop the common direction: allow each subsequent row to choose increasing or decreasing independently, provided that **within** that row all comparisons agree and are strict. The same absolute apex stencil can still be read up to sign: at a uniform comparison row the operator is either Δ or −Δ, so only the overall sign depends on that row's direction. No such claim is made for later rows with mixed signs across columns.

Let g have length L immediately after the strict alternating fold, and let the next k rows of signed comparisons be uniform, where 0≤k<L. Put P_k(j)=Σ_(a=0)^k binom(j,a), with binomial coefficients zero for a>j.

**Sorted minimum.** Sort g into increasing order. Its entry of rank j (starting at zero) is at least P_k(j), regardless of the direction word. This simultaneously bounds every quantile. Either all-increasing or all-decreasing later directions attain the bound. When k≥2, equality of the entire sorted row forces the directions to be all the same.

To see this, integrate each uniform row from its small boundary. In sorted order the new row is the initial value, then that value plus successive partial sums of the child magnitudes traversed either left-to-right or right-to-left. Every sum of j entries dominates the sum of the j smallest; the integer boundary costs at least one. Starting at the last row, minimize every entry there to one. Successive use of 1+Σ_(i<j)P_s(i)=P_(s+1)(j) gives the bound. Consistent orientations put the child in increasing traversal order at every integration. If a pair of neighboring directions differs, the child seen by its parent is strictly decreasing (the child length is at least two). Its first prefix sum is then strictly above the minimum, and strict excess somewhere survives every further prefix summation. So a genuine switch cannot attain equality of the sorted row, even though a switch may leave its maximum unchanged.

**An early prime-gap witness in either direction.** Assume L≥3, k≥2, and the alternating fold is fold r≥2. If g decreases, g_0≥P_k(L−1) reads only the first r input gaps. If g increases, put h_i=g_(i+1)−g_i>0. Its sequence is monotone because the second later row is uniform, and its sorted second-largest entry is at least P_(k−1)(L−3). In the preceding row u the increments are ±g_i with alternating signs. Choose parity i=0 if its first increment is positive and i=1 otherwise. Every two-step move of that parity satisfies u_(i+2)−u_i=−h_i. Each parity of indices in h contains one of its two largest entries (monotonicity puts them next to each other). Nonnegativity to the end forces u_0 or u_1 to be at least that large; if the preceding row is strictly positive, at least one larger. In this branch, too, both named u cells use only the first r raw input gaps. Absolute folding of a nonnegative row never increases its maximum.

For actual odd primes divide all positive-depth values by 2. Thus an input with this sign promise has one of its first r gaps at least 2P_(k−1)(L−3). In the full case k=L−1 this is 2^(L−2). The previous all-decreasing bound 2^L is stronger in that direction, but an unconditional O_r(log X/2^L) bound on the fraction of starts in [X,2X] now holds **even when later uniform rows switch direction**, by counting only the large gaps in the first r positions against O(X) total gap mass. One may truncate to a logarithmic L before counting if a longer chamber is considered. This places no bound on arbitrary stencils or on the prime-2 wall.

**A total-depth bound independent of the turning fold.** The [constant-direction total-depth observation](https://github.com/eliottcassidy2000/math/blob/16e465d2b7fa3d1997229f24d115bdf7eabb31b3/research/littlewood-gilbreath-full-alternating-chamber-uniform-total-depth.md) also extends to switching uniform directions. Let B be the total number of raw gaps, s=r−2, and n=B−s−1 the width after alternation. In a complete chamber one of the first two or last two full gaps is ≥2^(B−4), uniformly in r and in the direction word. If s=0, the largest g is at an end and the adjacent two preceding cells give the result. If s≥(B−1)/2, the last half-gap is at least Σ_(j=0)^s binom(B−1,j) by Newton summation with positive initial derivatives. Otherwise s≥1, and summing back to the last half-gap multiplies one of the first two u cells by at least binom(B−3,s−1)≥2^(s−1); use the first-cell g or the first-two-cell u lower bound above. When n≥3 that cell is at least 2^(n−3), so doubling the half-gap gives ≥2^(B−4); if n≤2 and s<(B−1)/2 then B≤4 and the bound is trivial. Thus among starts in [X,2X], for B≤X/(10 log X), the fraction is O(log X/2^B), now uniform even when the turning fold and all later uniform directions are chosen anew at each start. Counting uses the four fixed possible gap slots, not a union over turning folds or direction words.

Archive moves: [dominance-chain prefixes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b82cd162d38d0723595a8c1e69c215f0d7845df7/sources/project04-heterogeneous-jet-dominance-width-fpt-without-factoring.md) compare ordered prefix sums instead of total budgets; [Erdős odd omission matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-odd-omission-matching-stability.md) exposes when reversing order has a strict cost; [alternating Smith deletions](https://github.com/eliottcassidy2000/math/blob/0f59610351eee594268f8d3e12a98b876ec8e6ec/research/heraclitus_roth_axis_monomial_shifts_smith_cycle_interleaving_20261215.md) warns that an unordered extreme loses which named parity pays. Here the sorted bound alone does not give an early witness; the two-step parity argument does.

## Exact replay
Enumerate every direction word for lengths through ten, and both alternating phases whenever the first later row rises. Positive boundary minima are sufficient for checking the claimed signs and witnesses; arbitrary larger boundary values are covered by the proof.

```js
const check=()=>{
let checked=0;
const choose=(n,k)=>k<0||k>n?0n:k===0?1n:choose(n-1,k-1)+choose(n-1,k);
const P=(k,j)=>Array.from({length:k+1},(_,q)=>choose(j,q)).reduce((a,b)=>a+b,0n);
for(let L=3;L<=10;L++)for(let k=2;k<L;k++)for(let mask=0;mask<2**k;mask++){
 let g=Array(L-k).fill(1n);
 for(let t=k-1;t>=0;t--){let a=[1n];const h=(mask>>t&1)?g:g.slice().reverse();
   for(const z of h)a.push(a.at(-1)+z);g=(mask>>t&1)?a:a.reverse();
   const z=g.slice().sort((x,y)=>x<y?-1:x>y?1:0);
   if(z.some((x,j)=>x<P(k-t,j)))throw [L,k,mask,t];
 }
 if(g[0]>g[1]){if(g[0]<P(k,L-1))throw "decreasing endpoint";}
 else for(const e of [1n,-1n]){
   const S=[0n];for(let i=0;i<L;i++)S.push(S.at(-1)+e*(i%2?-1n:1n)*g[i]);
   const m=S.reduce((a,b)=>a<b?a:b),u=S.slice(0,2).map(z=>1n+z-m);
   if(u.every(z=>z<1n+P(k-1,L-3)))throw [L,k,mask,e];
 }
 checked++;
}
return checked;
};
if(check()!==2008)throw "replay count";
```
