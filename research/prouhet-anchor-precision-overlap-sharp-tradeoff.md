# The exact overlap price of literal radix precision under switch erasures

Let physically placed Prouhet switches preserve positional moments 0 through k−1. They must recover the literal gcd after any f switch erasures, except that a known radix-power loss of at most H is allowed:

    gcd of surviving jumps = (b−1)^k b^h,    0≤h≤H.

Fix k≥2 and a nonnegative integer H. Put n=f+1, D=H+1, n=qD+r with 0≤r<D. Then the optimal maximum occupancy is ceil(n/D), and the optimal number of co-occupied pairs is

    D binom(q,2) + rq.

Both optima hold simultaneously at every integer radix with the same bank. Here a co-occupied pair counts once per common site. The same minimum holds if instead counting pairs of stencils which meet at least once. Only their first marked sites need ever coincide. Equivalently, under occupancy cap c≥1 the sharp worst loss exponent is floor(f/c). This extends the [exact zero-loss anchor obstruction](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md), and does not claim optimal total span.

## An order statistic is necessary

Write each switch as z^a T(z), T(0)=±1. For every p|b and every erasure, the gcd valuation is exactly v_p(b) times the least surviving a. The admissible loss therefore requires at least f+1 starts among sites 0 through H: otherwise erase precisely those switches. Among any n of these starts, maximum occupancy is at least ceil(n/D). The pair cost is at least the sum of binom(t_j,2) across these first sites; transferring one starter from a bin of occupancy x to one of occupancy y with x≥y+2 reduces this sum by x−y−1. Thus the minimum is attained by D−r bins of size q and r of size q+1. A pair cannot have equal starts at two different sites, so this also bounds the count of distinct meeting pairs. This lower bound works already at one known radix.

## Isolating all sites after the first mark

Retain one sparse product stencil from the [all-order construction](https://github.com/eliottcassidy2000/abstract-structures/blob/5062a06fdb57d6eaabad53f9b03183dc862254ba/abstract-concepts/prouhet-all-order-asymptotically-optimal-two-switch-library.md). Let S be the finite set of primes dividing its steps. Add n companion stencils, each a product of k binomials (1−z^s), with mutually disjoint choices of prime steps across all companions, disjoint also from S. Within each companion select the steps successively larger than the running sum. In addition make the smallest such step larger than H and the largest site of any earlier companion. This ensures that the only contacts are at the prescribed starts. Translate the sparse stencil beyond every companion.

The divided jumps of any two unshifted templates are coprime at every radix. Indeed, at p where b=1 the geometric quotients evaluate to their steps, and at b≠1, b≠0 a common prime would give a multiplicative order dividing a step in each disjoint prime family. At p|b each unshifted constant term is a unit. Thus after translation and any allowed erasures the gcd is exactly (b−1)^k b^(min surviving a). At least one of the balanced early starts survives, proving attainment. This uses the same total mark upper bound as the all-order robust library, not extra marks to isolate the tail.

On any finite set of radices one may replace the sparse product by the [ideal switch from the finite-radix mark theorem](https://github.com/eliottcassidy2000/math/blob/41401d64c05c2b5396f2d3d71da604354c464258/research/prouhet-finite-radix-arbitrary-erasure-sharp-marks.md), by also taking all companion primes beyond every prime dividing its divided jump at the prescribed radices. Hence for sixth moments the overlap optima can be attained at the exact mark minimum 128(f+1)+14 on that radix set. For cubic-degree moments (k=4) the same method uses any compatible ideal sparse factor construction; the explicit replay below instead uses **quadratic moments** (k=3). With f=4,H=1 it gives occupancies 3 and 2 and exactly four pair collisions at the optimal 46-mark budget. Every two-survivor gcd is checked at b=2,7,10.

```js
const f=4,H=1,k=3;
const P=(steps,h)=>{let A=[[h,1n]];for(const s of steps)A=A.concat(A.map(([x,a])=>[x+s,-a]));const M=new Map;for(const [x,a] of A)M.set(x,(M.get(x)||0n)+a);return [...M].filter(([x,a])=>a);};
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
const bank=[];let last=H;
for(let i=0;i<=f;i++){
 const h=Math.floor(i*(H+1)/(f+1)),S=[];let span=0;
 for(let j=0;j<k;j++){let v=Math.max(5,last+1,span+1);while(!prime(v))v++;S.push(v);span+=v;last=v;}
 bank.push(P(S,h));last=Math.max(last,h+span);
}
bank.push(P([1,2,3],last+1));
const M=new Map;for(const A of bank){if(A.some(([x,a])=>a!==1n&&a!==-1n))throw Error("coefficients");for(const [x] of A)M.set(x,(M.get(x)||0)+1);}
const loss=[...M.values()].reduce((z,v)=>z+v*(v-1)/2,0);
if(loss!==4||Math.max(...M.values())!==3||bank.reduce((s,a)=>s+a.length,0)!==46)throw Error("budget");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
for(const b of [2n,7n,10n]){
 const V=bank.map(A=>A.reduce((s,[x,a])=>s+a*b**BigInt(x),0n));
 for(let i=0;i<bank.length;i++)for(let j=i+1;j<bank.length;j++)
  if(gcd(V[i],V[j])!==(b-1n)**BigInt(k)*b**BigInt(Math.min(bank[i][0][0],bank[j][0][0])))throw Error([b,i,j]);
}
console.log({marks:46,pairCollisions:loss,anchorOccupancies:[M.get(0),M.get(1)]});
```

## Archive crosswalk

- [June Lonely Runner max-gap pigeonhole](https://github.com/eliottcassidy2000/math/blob/aaf513d5571fb3b000b0c870365fbdb69449895e/05-knowledge/hypotheses/INDEX.md): splitting a fixed count over named gaps forces a maximum. Here balancing *attains* the bound, but only after the arithmetic construction makes all later sites disjoint.
- [September Bernoulli boundary probes](https://github.com/eliottcassidy2000/math/blob/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7/05-knowledge/results/bernoulli_boundary_20260925.md): boundary atoms can encode a valuation that a bulk histogram misses. The first physical site is the entire radix-prime valuation here; the first site says nothing about nonradix common factors.
- [November Moore route erasure machine](https://github.com/eliottcassidy2000/math/blob/c638034d3533ade1073d1606a28171b30ca041cf/05-knowledge/results/moore_fixed_order_spectra_20261124/MOORE-ROUTE-MACHINE.md): separate the lost object from the reconstruction gate. A lost switch removes one anchor even if that anchor is shared; erasing a whole site would remove several at once and would require a different law, as would an incorrect Gilbreath prime flag. The result does not address prime-weighted cancellation or Moore existence.

## Wrong reports as well as erased switches

For the [order-statistic robust gcd](https://github.com/eliottcassidy2000/math/blob/f4e9ef1f3890bfb38acb2e52f7bd906ff9838e0c/research/prouhet-errors-erasures-factorization-free-robust-gcd.md), each prime valuation is the (t+1)-st smallest reported valuation. With e erased and t arbitrary wrong reports, replace n=f+1 by n=e+2t+1 in the same overlap formulas, and use n companions plus the sparse stencil. At every nonradix prime, at most one honest template has excess valuation (pairwise coprimality). Thus at least n initially reach the target. At every radix prime, at least n initial reports have start ≤H. Even after e erasures and t high corruptions, at least t+1 remain below the tolerated ceiling. At most t low corruptions cannot force a subtarget estimate.

At radix primes the raw robust gcd may produce **different normalized loss exponents at different primes**, so its extra factor need only divide b^H, not be an integer power of b. For instance set b=6, D=5^k and consider reports D,6D,36D,216D with the first changed to 8D. The second-smallest valuations at 2 and 3 are 2 and 1, giving radix part 12. To retain a coherent b-power use a split read without factoring: remove all prime factors shared with b from each report by dividing by gcd(|x|, b^L), with L equal to the binary bit length of |x|. Apply the robust gcd to these stripped reports. Separately read the largest a for which b^a divides each original report, and take the (t+1)-st smallest; reattach that single b-power. An honest report gives exactly its start. Zero or other invalid reports can be replaced with a fixed dummy before both operations. They consume wrong-report budget.

The occupancy bound for this read is sharp: if fewer than e+2t+1 starts lie at ≤H, use e erasures and t replacements with larger exponents to leave at most t such reports. Then the (t+1)-st cannot stay at ≤H. The same argument gives the sharp pair-overlap formula with n=e+2t+1. This is a statement about the order-statistic read with physical stencil constraints, not a coding-theoretic lower bound for every possible decoder.
