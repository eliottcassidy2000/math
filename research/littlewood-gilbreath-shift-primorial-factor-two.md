# The exact primorial shift costs at most a factor two

For the [Gilbreath shift packet](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md), take (L\ge12) marks (t_j+ju), where (t=(0,0,2,9,17,17,35,35,\ldots)). Let (P_L) be the product of the odd primes at most (L-6). The least locally admissible positive shift is **always either (P_L) or (2P_L)**. Two is necessary at (L=12,16,21,22,42,58,88) among (12\le L\le114). This sharp constant is for local admissibility, not an existence claim for consecutive primes.

## Why almost all fringe primes cannot obstruct

The tail forces (P_L\mid u); after choosing a multiple of (P_L), only primes (L-6<p\le L) can obstruct. If (p\mid u) its five constant residues cannot exhaust any odd prime (including 3 or 5 directly). Otherwise write (d=L-p\in\{0,1,2,3,4,5\}). The indices (6,\ldots,L-1) hit all residues modulo (p) except (d,\ldots,5). For each missing index (j), some (i\in\{0,\ldots,5\}) has to furnish its residue, which gives
[
(j-i)u=t_i-35\pmod p.
]
Equivalently the forbidden (u)'s lie in the intersection, over (j=d,\ldots,5), of the six candidate fractions ((t_i-35)/(j-i)), omitting zero denominators for (p>35). Over the rationals the intersection is empty for (d\le3), is ({-35/4}) at (d=4), and is ({-7,-35/4,-11,-13,-18}) at (d=5). This is checked by the candidates for indices 3,4,5: 4 and 5 first leave (-35/4), and 3 eliminates it. The case (d=5) is just the list furnished at index 5.

The same rational intersection applies modulo any prime (p>350): two distinct fractions have nonzero cross-difference of absolute value at most (2\cdot35\cdot5). In particular at large (L), only (p=L-4) or (p=L-5) can matter, and at most one is odd prime. Neither forbidden set over the rationals contains a value and its double. The corresponding cross-differences after doubling have absolute value at most 420 (numerators at most 35, denominators at most 4). Thus at any such prime over 420 at least one of (P_L,2P_L) passes.

For primes at most 421, the exact replay checks that the rational pattern has no exception at (L\ge115), and no forbidden set there contains both (u) and (2u). This closes every (L\ge115). For (12\le L\le114) we test the actual two primorial residues against every fringe prime. The occasional small-prime doubling collisions do not hit both actual choices.

```js

const A=[0,0,2,9,17,17], P=[];
for(let n=2;n<=421;n++)if(P.every(p=>p*p>n||n%p))P.push(n);
const mod=(a,p)=>(a%p+p)%p;
const rational=[[],[],[],[],[[-35,4]],[[-7,1],[-35,4],[-11,1],[-13,1],[-18,1]]];
const anomalies=[], twice=[], actual=[], two=[];
for(const p of P.filter(p=>p>5))for(let d=0;d<6;d++){
 const L=p+d, avail=[];
 for(let u=1;u<p;u++)if(new Set(Array.from({length:L},(_,j)=>mod((A[j]??35)+j*u,p))).size===p)avail.push(u);
 const expected=Array.from({length:p-1},(_,i)=>i+1).filter(u=>rational[d].some(([a,b])=>mod(b*u-a,p)===0));
 if(avail.join()!==expected.join())anomalies.push([L,p,d,avail]);
 if(avail.some(u=>avail.includes(2*u%p)))twice.push([L,p,d]);
}
for(let L=12;L<=114;L++){
 const Q=P.filter(p=>p>2&&L-6<p&&p<=L);
 const moduli=Q.map(p=>P.filter(q=>q>2&&q<=L-6).reduce((s,q)=>s*q%p,1));
 const ok=k=>Q.every((p,i)=>new Set(Array.from({length:L},(_,j)=>((A[j]??35)+j*k*moduli[i])%p)).size<p);
 let k=1;while(!ok(k))k++;
 if(k>2)actual.push([L,k]);if(k===2)two.push(L);
}
if(anomalies.some(([L])=>L>=115)||twice.some(([L])=>L>=115)||actual.length||two.join()!=="12,16,21,22,42,58,88")throw Error("unexpected fringe");
```
