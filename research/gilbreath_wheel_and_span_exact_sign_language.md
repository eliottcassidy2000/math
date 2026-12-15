# What an exact span adds to a Gilbreath residue chart

**Unconditional:** A directed path gives the exact possible strict comparison words for positive integer gap lifts of a given residue pattern and total span. Actual consecutive-prime windows show the sharp onset of modular ambiguity even when both the full ordered mod-30 chart and exact span are given. **Conditional on the prime (k)-tuples conjecture:** for any odd prime and any fixed finite wheel there is a single ordered residue chart and exact span supporting every prescribed modular zero/nonzero word in the second difference row, on actual consecutive-prime windows.

This extends the [short-span three-gap test](https://github.com/eliottcassidy2000/each-problem/blob/9e5029a0c7b105d37d2c3a5142723e0acf38c9a1/gilbreath/short-prime-span-forces-joint-mod-three-comparison-sign.md) to complete first-layer sign words. The [order-chamber atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md) distinguishes formal orientations from realized comparisons. Here the comparison graph is a path, so all orientations are acyclic, but each chamber has a different first allowed span.

## Sharp span of a comparison word

Let the half-gaps (g_i) have positive residue representatives (r_i) in ({1,…,W}) modulo (W). For each requested strict comparison orient the adjacent edge (u\to v) towards the larger gap. Write (g_i=r_i+Wk_i), (k_i\ge0). The edge is exactly (k_v\ge k_u+1_{r_v\le r_u}). In topological order, set (k_v) equal to the maximum of zero and all the predecessor demands. This computes the coordinatewise least feasible vector by induction, so its sum gives the exact minimum half-span (T). Equivalently, each (k_v) is the maximum weighted path length ending at (v).

Every half-span (S\ge T) with (S\equiv\sum r_i\pmod W) occurs in this same chamber: add (S-T) to the gap at any sink, which breaks no comparison. Thus there are no holes after the threshold on the correct progression. One can prescribe arbitrarily large lower bounds on the individual gaps by initializing each coordinate with its least admissible exponent instead of zero. A common bound on the total span gives a finite filter on sign words, not a prime sufficiency test.

## An exact mod-30 prime counterpair

The ordered residues of both windows are ((1,13,17,19)\bmod30). Both raw spans are 48.

| Consecutive primes | Half-gaps | Signed right-minus-left comparisons | Twice-folded half-gap apex |
|---|---|---|---:|
| 11731, 11743, 11777, 11779 | (6,17,1) | (11,−16) | 5 |
| 16141, 16183, 16187, 16189 | (21,2,1) | (−19,−1) | 18 |

The first apex is divisible by five and the second is not. The two comparisons are (1,-1\pmod5); the modular zero needs *opposite integer signs*. The half-gap residues mod 15 are ((6,2,1)). The first half-spans in increasing, decreasing, peak and valley chambers are respectively (54,9,24,24). Thus 48 is the exact first raw span at which the residue chart admits both verdicts even on integer lifts, and the prime windows attain it. Giving the ordered residues and span does not compute the modular verdict. Subtracting one from all half-gaps has no effect below that row.

## One fiber can carry every second-row word (conditional prime realization)

Fix an odd prime (q), a finite wheel, and (n) gaps. Enlarge the wheel to an even modulus (2W) divisible by (q) and every prime up to (n+1). Prescribe (P_j\equiv j^2-c\pmod q), (0\le j\le n), with (c) a nonsquare. Lift each to a unit mod the (q)-power in the wheel, and use residue 1 at its other prime powers. This determines one ordered unit chart and gives (g_{i+1}-g_i\equiv1\pmod q). After the first fold, the residues are the first comparison signs, as (+1) and (-1). The second-fold cell is zero mod (q) precisely when its two signs agree; (q) odd makes disagreement detectable.

Choose the first comparison sign and flip it exactly where the target second-row word requests nonzero. The path construction realizes all (2^{n-2}) words for (n\ge2). All their first possible half-spans have the same class modulo (W), so the greatest first half-span is a **single exact span shared by all words**. Likewise any common lower bound on all gaps can be included. This part is an exact assertion about positive integer lifts.

To pass to consecutive primes, fix one lift and choose increasing offsets (b_j) with these gaps and the chart's starting residue mod (2W). Make (P_j=Gn+u+b_j) with (G) a multiple of (2W) and (u=0\bmod 2W). For each non-bank offset (t) between the endpoints, add a distinct auxiliary prime greater than the span and coprime to (2W), and impose (u=-t) at that prime. This is the hole-closing CRT from [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/pdf/1311.7003). At primes dividing (G) all bank forms are nonzero, and at other primes there are at most (n+1) forbidden classes but the prime is greater than (n+1). The forms are admissible. The **full** prime-tuple conjecture makes all (n+1) forms prime infinitely often, and then the hole-closing congruences give actual consecutiveness. Maynard's subset theorem alone does not preserve this prescribed word or its exact span.

This is a local loss-of-information result, not a claim about frequencies, unconditional arbitrarily late mixed-chart witnesses, or the anchored Gilbreath wall.

## Replay (Node.js)

The replay checks primality and consecutiveness by trial division and compares the longest-path minimum against every lift with exponents below the path's length. The longest path has at most (n-1) edges, each weight at most one, so that range necessarily contains every minimum. It checks 24,062 residue/word cases.
```js
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(d=>n%d);
for (const P of [[11731,11743,11777,11779],[16141,16183,16187,16189]]) {
  const actual=Array.from({length:P[3]-P[0]+1},(_,i)=>P[0]+i).filter(prime);
  if (String(P)!==String(actual) || String(P.map(x=>x%30))!=="1,13,17,19") throw Error("primes");
  let a=P.slice(1).map((x,i)=>(x-P[i])/2), s=Math.abs(Math.abs(a[1]-a[0])-Math.abs(a[2]-a[1]));
  console.log(a,s);
}
function minima(r,W,mask){
 let n=r.length,g=r.slice(),A=Array.from({length:n},()=>[]),d=Array(n).fill(0);
 for(let i=0;i+1<n;i++){let u=i,v=i+1;if(mask>>i&1)[u,v]=[v,u]; A[u].push(v);d[v]++;}
 let queue=d.flatMap((x,i)=>x?[]:[i]);
 for(const u of queue)for(const v of A[u]){
   let k=Math.floor((g[u]-r[v])/W)+1;
   g[v]=Math.max(g[v],r[v]+W*k);
   if(!--d[v])queue.push(v);
 }
 return g.reduce((a,b)=>a+b,0);
}
let count=0;
for(let W=2;W<=4;W++)for(let n=2;n<=5;n++)for(let c=0;c<W**n;c++){
 let r=Array.from({length:n},(_,i)=>1+(Math.floor(c/W**i)%W)),b=Array(1<<(n-1)).fill(Infinity);
 for(let z=0;z<n**n;z++){
   let a=r.map((v,i)=>v+W*(Math.floor(z/n**i)%n));let mask=0,strict=true;
   for(let i=0;i+1<n;i++){if(a[i]===a[i+1]){strict=false;break;}if(a[i]>a[i+1])mask|=1<<i;}
   if(strict)b[mask]=Math.min(b[mask],a.reduce((x,y)=>x+y,0));
 }
 for(let mask=0;mask<b.length;mask++){if(minima(r,W,mask)!==b[mask])throw Error([r,W,mask]);count++;}
}
console.log(count);
```
