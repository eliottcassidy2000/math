# Full comparison signs give an exact last-prime radius

This combines the [terminal-prime residue obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) with the [full-sign integer-tape aliases](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md). Instead of altering a whole tape, fix the actual consecutive prime prefix from 2 and permit only the terminal prime to change. Signs include zero ties.

## Exact radius

Write p_0=2. At depth t counted from the first **gap** row, keep p_0,...,p_t fixed and change p_(t+1) by an integer delta>0. Use x_0 for the original final gap and A_j for the unaffected left driver at each successive comparison along the final gap's right-edge path. Compute
```
u_(j+1)=x_j-A_j,  x_(j+1)=|u_(j+1)|,
eps_(j+1)=eps_j sign(u_(j+1)),  eps_0=1.
```
If any original u is zero, no positive delta preserves the sign board: up to the first tie the perturbed input to that comparison differs by exactly +delta or −delta, so the tie is lost. Otherwise the affected output in row j equals x_j+eps_j delta as long as its sign is preserved. The precise allowable radius is therefore
```
R = min { x_j - 1 : eps_j = -1 }, 
```
with infinity for an empty set. All integer changes 0<delta≤R and no others preserve every sign. If input and whole triangle residues mod M are also pinned, require delta divisible by M; this is sufficient because all changes on the right edge are ±delta. To additionally preserve endpoint primality one must check p_(t+1)+delta; nothing here asserts that a later prime is the immediate successor.

With a finite modulus coprime to the original terminal prime, an infinite radius gives infinitely many prime alternatives by Dirichlet, and their apex values grow linearly. If R is finite and smaller than M then the signs and residues rule out every distinct larger terminal integer, not just primes.

## Consecutive-prime replay

Through depths t=1,...,8191 (last terminal prime 84047), there are **8189** right edges with an exact tie, **no** finite positive radii, and only two unbounded radii: terminal primes 5 and 11, at gap depths 1 and 3. In particular through this range these are the only actual prefixes admitting any strictly larger terminal integer that preserves the whole sign board; restricting to terminal primes and a fixed residue bank only removes possibilities. For example 11→17 at the prefix 2,3,5,7,11 preserves both signs and residues mod 6 while changing the apex from 1 to 7. This example skips two primes. The finite census neither excludes new unbounded radii later nor proves Gilbreath.

A useful sufficient tie test: if the affected path and its left drivers lie in {0,2} on a segment containing two drivers equal to 2, some comparison in that segment ties. Without ties, the first driver 2 must meet 0, then the path is 2 and remains 2 across all zero drivers, so the next 2 ties. Turning this into a theorem for true prime prefixes requires control of a binary right-edge segment and of its nonzero drivers. Merely knowing residues does not give that control.

## Structural comparison

In the [signed Witt joint mark test](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md), a shared prime ray imposes a relation invisible to separate height checks. Here an actual tie collapses the entire signed endpoint fiber to one point; nonzero turns only impose inequalities. Read the exact signs, not just comparisons ordered by size. The [same-prime-cell interval algorithm](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_bounded_last_gap_residue_intervals_and_cramer_scale_scan_20261214.md) remains the right tool without the sign restriction.

## Replay

Each triangular cell reuses the derivative and radius of its right parent, because only that parent depends on its terminal input. Iterating left to right in-place leaves that right parent unreadable only after it is no longer needed. This takes quadratic time and linear memory.
```js
const N=8192,B=105000,bad=new Uint8Array(B),p=[];for(let i=2;i<B;i++){if(bad[i])continue;p.push(i);if(i*i<B)for(let j=i*i;j<B;j+=i)bad[j]=1}
const Y=Int32Array.from({length:N},(_,j)=>p[j+1]-p[j]), E=new Int8Array(N).fill(1), R=new Float64Array(N).fill(Infinity);
let open=[], bounded=[], stats={ties:0,nonzeroFinite:0,nonzeroInfinite:0,accept6:0};for(let t=1;t<N;t++){
for(let j=0;j<N-t;j++){let d=Y[j+1]-Y[j],h=Math.abs(d);Y[j]=h;E[j]=Math.sign(d)*E[j+1];R[j]=E[j]===0?0:E[j]===-1?Math.min(R[j+1],h-1):R[j+1]}
if(E[0]===0)stats.ties++;else if(R[0]===Infinity){stats.nonzeroInfinite++;open.push([t,p[t+1],Y[0]])}else {stats.nonzeroFinite++;if(R[0]>=6)bounded.push([t,p[t+1],Y[0],R[0]])}
if(R[0]>=6)stats.accept6++;
}
console.log({stats,open,bounded:bounded.slice(0,20),last:p[N]});

```
