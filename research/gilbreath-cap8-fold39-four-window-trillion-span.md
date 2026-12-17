# Four cap-eight fold-39 windows need a trillion-scale span

Extending [the two- and three-window packing results](https://github.com/eliottcassidy2000/math/blob/55761ef6e07c1d0333c3d7059272901347870b44/research/gilbreath-cap8-fold39-billion-spacing-and-1e21-sieve.md), the **minimum span of four starts is 1,019,146,938,810** in the joint modular relaxation. This also bounds the span of actual cap-eight windows with starts above 163. No actual equality example is asserted, and the cap still applies.

Exactly two marked configurations attain the bound, related by reversal (same width for every word):

| Ordered words | Displacements from first start |
|---|---|
| A′, A, C, C′ | 0; 32,868,646,230; 163,542,359,400; 1,019,146,938,810 |
| C, C′, A′, A | 0; 855,604,579,410; 986,278,292,580; 1,019,146,938,810 |

Thus the best four-start packing contains the globally tight three-start packing at one end. It cannot be obtained by just repeating the best pair, or even by appending a copy at the three-start span.

## Proof and replay

Use the same marked residues mod M=223092870 and 41-site words as the precursor. For each first word and each possible later word, enumerate every positive displacement D=r_j−r_i+dM up to the claimed span. No d beyond ceil(span/M) can contribute. At every prime p dividing M, the individually marked residues already agree and avoid zero. At every other prime p≤163, precompute the residue mask of each word at each displacement mod p. Reject if the union covers all p residues. No larger prime can be covered by 164 sites since the next prime is 167. These tests are both necessary and sufficient for modular admissibility, by CRT on the obstructable primes; they imply no theorem asserting actual simultaneous prime windows. For an actual start above 163, all tested primes are too small to be prime exceptions.

Mirroring the [shared-incidence principle in the observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), carry the full union mask through each added word. Pair and triple step failures can prune because union is monotone, but pair or triple success cannot certify a quadruple. The bounded exhaustive replay below reports only the two displayed equality patterns (indices 0,1,2,3,4,5 denote A,B,C,A′,B′,C′).

```js
function search(bound) {
const w=["1212313212331333234231243242313321234321","1212313212331333234233432423133212342121","1233132123313332342312432423133212342121"];const r=[148543511,19384481,89834861,74549171,203708201,133257821],M=223092870;const A=r.map((_,i)=>{let v=[0];for(const h of [...w[i%3]][i<3?"slice":"reverse"]())v.push(v.at(-1)+2*Number(h));return v});const P=[];for(let p=2;p<=163;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const Q=P.filter(p=>p>23);const full=Q.map(p=>(1n<<BigInt(p))-1n), masks=Q.map((p,l)=>A.map(a=>Array.from({length:p},(_,s)=>a.reduce((m,x)=>m|1n<<BigInt((x+s)%p),0n))));
let sum=[],best=bound,hit=[];for(let i=0;i<6;i++){const mark=masks.map(m=>m[i][0]), kept=[];for(let j=0;j<6;j++)for(let d=0;d<=Math.ceil(bound/M);d++){const D=r[j]-r[i]+d*M;if(D<=0||D>best)continue;const b=masks.map((m,l)=>m[j][D%Q[l]]);if(b.every((m,l)=>(m|mark[l])<full[l]))kept.push({D,j,b});}kept.sort((a,b)=>a.D-b.D);let tri=0;for(let a=0;a<kept.length;a++){const h=kept[a], mh=mark.map((v,l)=>v|h.b[l]);for(let b=a+1;b<kept.length;b++){const k=kept[b];if(k.D>best)break;if(k.b.some((v,l)=>(v|mh[l])===full[l]))continue;tri++;const mk=mh.map((v,l)=>v|k.b[l]);for(let c=b+1;c<kept.length;c++){const q=kept[c];if(q.D>best)break;if(q.b.some((v,l)=>(v|mk[l])===full[l]))continue;if(q.D<best){best=q.D;hit=[]}hit.push([i,h.j,k.j,q.j,h.D,k.D,q.D]);}}}sum.push([kept.length,tri]);}return {sum,best,hit};}
console.log(search(1019146938810));
```
For the finite prime occurrence question the earlier cutoff 10^21 is separate; this is a spacing theorem, not an extension of the absence cutoff.