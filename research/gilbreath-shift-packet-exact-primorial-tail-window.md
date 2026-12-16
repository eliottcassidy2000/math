# The shifted packet has an exact primorial spine and a six-position fringe

The [ten-prime certificates at shift fifteen](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) and the [eleven-endpoint test](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md) concern the half-offset packet
\[
h_j(u)=t_j+ju,\qquad t=(0,0,2,9,17,17,35,35,\ldots),\quad 0\le j<L.
\]
Actual offsets are twice these. We study only prime-tuple local admissibility: at every prime some residue of the start remains available. This does not assert consecutive prime realizations.

For \(L\ge12\), set \(P_L=\prod_{3\le p\le L-6}p\), over odd primes. Every admissible shift is a multiple of \(P_L\), and after this restriction only odd primes in the **six positions** \(L-5,\ldots,L\) can matter. Indeed if \(u\not\equiv0\bmod p\), the tail has a complete mod-\(p\) circuit exactly once its length reaches \(p\); this forces every odd prime \(p\le L-6\) into the shift. For a prime dividing \(u\) the occupied residues come only from \(\{0,2,9,17,35\}\) and never fill any odd prime: check 3 and 5 directly. The factor 2 never obstructs the physical offsets, and primes greater than \(L\) have too many residues. These statements give the exact necessary and sufficient fringe test.

**At most six bad multiplier residues per fringe prime.** For such a prime \(p\) let \(u=P_L k\). At \(k=0\bmod p\) the packet is admitted. For \(k\ne0\bmod p\), pick any one index \(j_*\bmod p\) missing from the tail indices \(6,\dots,L-1\); such an index exists because \(p>L-6\). A forbidden multiplier must cause the missing residue \(35+j_*u\) to be furnished by one of the six early offsets \(t_i+iu\). For each \(0\le i<6\) this specifies at most one multiplier residue, because \(p\ge7\) and \(t_i\ne35\bmod p\) for all \(i\) except when \(p\) divides one of \(35,33,26,18\). Even in that exceptional case the only potential degeneracy is also \(i=j_*\bmod p\); for an unconditional clean bound just take \(p>13\). Thus for \(L\ge24\) all fringe primes exceed 13 and there are at most two of them (three primes in six consecutive positions above 3 would require gaps 2 and 2, which force a multiple of 3). Among the first thirteen positive multipliers, at most twelve are excluded: they are distinct modulo every fringe prime. In particular the least admissible shift is always at most \(13P_L\) for \(L\ge24\). This establishes a constant-factor exact-primorial law, rather than a product bound that automatically charges every possible fringe prime. It is an admissibility bound, not a prime-height bound.

For instance at \(L=13,14,15\) the least shift is 105; at 16 it is 210; at 17 and 18 it is 1155. A straightforward exact verifier is:

```js
const head=[0,0,2,9,17,17], ps=[];
for(let p=2;p<=100;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
function least(L){
 const s=ps.filter(p=>p>2&&p<=L-6).reduce((s,p)=>s*BigInt(p),1n);
 const fringe=ps.filter(p=>p>2&&p>L-6&&p<=L);
 for(let k=1;;k++)if(fringe.every(p=>{
   const b=k*Number(s%BigInt(p))%p;
   return new Set(Array.from({length:L},(_,j)=>((head[j]??35)+j*b)%p)).size<p;
 }))return s*BigInt(k);
}
if([13,14,15,16,17,18].map(least).join()!=="105,105,105,210,1155,1155")throw Error("fringe");
```
