# A delayed wheel failure can also have positive densities of congruent runs

The [long-ramp countermodel](https://github.com/eliottcassidy2000/math/blob/197ece1c7d0bffa55add67bf73cb66848d33d79c/research/ramanujan-gilbreath-late-wheel-failure-with-asymptotically-sharp-log-gaps.md) retains prime-like sizing but does not have the residue-run behavior used in the [unbounded odd-driver theorem](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md). A different ramp schedule keeps the following properties simultaneously, for Q=105 or 1155:

* Every prime through 19,999,999 is kept exactly and all later candidates are coprime to 2Q.
* The first failure can be arbitrarily late. Uniformly over its placement, a_n=n log n+n log log n+O_Q(n) and the gaps are O_Q(log n). Away from the single failing pulse the gaps are log n+log log n+O_Q(1), apart from the common finite startup.
* For each fixed run length L, starts of L consecutive terms all in either one of the classes 1 or 3 mod 4 have positive lower density **in candidate index**. This remains true with the pulse, uniformly over its placement. These are consecutive terms of a composite-bearing model, not consecutive primes.

This construction **does not** match the earlier ratio-1 logarithmic bound at the failing gap. It tests the combination of bounded logarithmic gaps and genuinely positive-density residue runs, not the sharper combination with ratio 1 at every point.

## Change the ramp schedule, not the verified seam

Start with the prime-to-plateau seam and its verified binary row (R=161 or 2249). From plateau half-gap Q take one increasing ramp of length Q. Each ramp increases the half-gap by one per step. The wheel computation 17+i(i+1) mod Q, with −67 a nonsquare at each prime factor of Q, gives all intermediate residues and returns to 17. This first ramp leaves even half-gap 2Q.

After the first ramp, take every ramp to have length 2Q. Each subsequent plateau half-gap H is even and is a multiple of Q. The wheel return still holds at every ramp. The displacement over a ramp from H is 2JH+J(J+1), J=2Q. This is 2 mod 4. The long constant plateaus therefore alternate between the **two different residue classes mod 4**; there is no alternation inside a plateau because its even half-gap gives physical gap divisible by 4.

Place ramp j (with post-ramp half-gap H_j) at half-gap address 2^(m_j)+R with m_j=M+ceil((2H_j−log(2H_j))/log 2), taking fixed M large to clear the genuine seam. Their separations in the exponent are bounded above by a constant depending only on Q and bounded below by at least two. In each interval between two ramp starts, both the actual half-gap and (log n+log log n)/2 stay within a constant of H_j. The two-term density follows by summing. The binary row remains unchanged near the original left boundary: after the seam the first differences are 0 or 1, and every tile that straddles the seam sees the same inputs it did in the original construction.

At the old endpoint n=2^(m_j+1)−1+R, its integer control sum S is H_j+O_Q(j). Indeed there are two constant-width boundary supports per ramp at depth R, all at addresses 2^(m_i)+a or 2^(m_i)+2Q+a for 0≤a<R (use Q instead of 2Q for the first ramp). Each address has uniformly bounded popcount. Reversed Pascal at this endpoint makes its contribution at most 2 raised to that popcount, as in the long-ramp proof. The initial seam has a fixed finite charge. Since H_j grows linearly with j, S=O_Q(H_j). Choose the pulse as the least multiple of Q greater than S+1; the wall first fails at that append, because no fold on the pulse branch changes sign. Return to the same gap schedule after it. The pulse translates later candidate positions by a multiple of 2Q and leaves the wheel unchanged. Its translation is O_Q(log n) at and after the pulse, so the uniform O_Q(n) density remainder absorbs it. This also explains why the present proof gives only an O_Q(log n) failing gap.

## Positive lower run densities survive a pulse

Consecutive ramp-start addresses have ratios between two constants 1<c<C<∞. The ramps themselves have bounded length. Consequently, for every sufficiently large index cutoff X, each of the four preceding *complete* plateaus has length at least c_Q X for some c_Q>0 independent of the cutoff or selected pulse. With no pulse, two consecutive plateaus already give both residue classes. A single pulse can split at most one of the four complete plateaus, and can swap the classes on the whole suffix following it. Among the other three complete plateaus, two consecutive ones lie on the same side of the pulse (if the pulse lands between two plateaus, there are four available). They still give opposite classes. Removing at most L−1 starts at a plateau's far end proves the lower-density assertion. This uses only lower density of flat runs; it does not claim the frequencies of general mod-4 patterns, short gaps, or prime completeness.

## Finite residue replay

```js
for(const Q of [105,1155]){
  const F=[3,5,7,11].filter(p=>Q%p===0);
  let H=Q;
  for(const J of [Q,2*Q,2*Q,2*Q]){
    const d=i=>2*i*H+i*(i+1);
    for(let i=0;i<=J;i++)
      if(F.some(p=>(17+d(i))%p===0))throw Error("wheel");
    if(d(J)%(2*Q)!==0)throw Error("return");
    if(H%2===0&&d(J)%4!==2)throw Error("class");
    H+=J;
    if(H%2!==0||H%Q!==0)throw Error("plateau");
  }
}
```
There is no conflict with divergence of the odd-driver budget: the upper bound at the selected endpoints is linear in the number of ramps, not constant. The true-prime target still needs a comparison that grows fast enough, or an arithmetic mechanism beyond these synthetic proxies.
