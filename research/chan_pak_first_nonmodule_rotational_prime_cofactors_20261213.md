# First nonmodule two-rotation Chan–Pak prime heights

**Exact all-order window.** Let p≥11 be prime, H(T)=7p, and let an order-seven automorphism move at least two seven-orbits. Up through p=14,617,687 the following are the only possibilities for the strong component containing the moving orbits. There are exactly two moving orbits; the other strong components of T are singleton padding.

| Strong component | Possible prime cofactors |
|---|---|
| Bare two-orbit board, 14 vertices | 2,158,693; 2,163,467; 3,513,421; 3,520,009; 3,550,843 |
| One distinguishing fixed vertex, 15 vertices | 9,777,541; 11,532,043; 11,559,307 |
| Two fixed vertices in the same strong component, 16 vertices | 9,960,169 |
| 17 or more vertices | None in this range |

In particular the first augmented cofactor is **9,777,541 at every order**, not just among 15-vertex hosts. The first such 16-vertex cofactor is **9,960,169**. Both now also have explicit p witnesses on a one-apex spine.

## Reductions and scope

The initial threshold 2,916,837 was already proved in the [December 3 archive](../05-knowledge/results/paley21_quintic_ports_20261203/PALEY.md). [Fermat](https://github.com/eliottcassidy2000/math/commit/4a952c0e8805c69be9e06fd88e2e01cf83e78b82) extended it to 4,375,255 using the first strong-extension gap, with the five published bare-pair primes. [Riemann](https://github.com/eliottcassidy2000/math/commit/f839694d32f3eaca0422ec0fc06a8f0cdc2aecef) established the least 15-vertex prime case. We retain a second fixed vertex when the first gap test does not suffice, enabling the all-order statement above.

As in those proofs, if all seams were uniform then two independent seven-rotations would force 49|H. A mixed pair U is strong and has H(U)≥4,698,337. A third moving orbit would cost a factor at least 175 by disjoint path-count supermultiplicativity, so cannot fit. The strong component containing U is invariant, and its H/7 is an integer >1. Hence all other components are singleton by primality.

If U is not bare and no fixed vertex distinguishes its two blocks, U is a module in the strong component. Contracting it gives a strong quotient with a directed triangle through the contracted mark. In the induced lift on U and the other two vertices, the count is 3H(U)+P₂(U)≥16H(U). This elementary bound alone gives p≥10,739,056, not enough for the present interval. The exact two-run bound for all mixed seams is **147,145,481 paths** [independently proved by Littlewood](https://github.com/eliottcassidy2000/math/commit/879d29002788388de442b19796e4fc05335d0144), and suffices here since 7·14,617,687=102,323,809. Thus any proper strong enlargement in range contains a distinguishing fixed vertex and an induced 15-vertex strong V.

Use the [positive induced-extension gap](../05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md#1-a-constructive-shuffle-closes-the-general-extension-bound): an increase from H(V) costs at least (H(V)+1)/2. Equality of counts under a proper strong enlargement is impossible here. If V is not homogeneous, one outside vertex x has both orientations into V and makes V+x strong. Because V is strong, some arc goes from the out-neighbors of x to its in-neighbors, so the one-vertex gap applies. If V is homogeneous, the directed triangle through the contracted mark costs at least 17H(V), as above with 15 vertices. The same argument applies to strong V+x.

The complete 15-vertex scan has exactly eight distinct cofactors below 9,745,125 (range 2,916,837 to 2,949,849), seen in 32 normalized tagged seam encodings. Only those can extend within the announced cutoff by the 3/2 gap. A further fixed vertex has just three binary incidences, one to each rotating block and one to the previous fixed vertex. The constant assignments cannot make a strong extension. The 192 other extensions have minimum cofactor **9,906,467**. A proper enlargement of any such board has cofactor >14,617,687 by the same gap. This justifies why the finite census classifies every order.

## Witness coordinates and an independent apex calculation

Within each rotating orbit, x→y when y−x belongs to the given difference set. The first block beats the second on the given seam offsets. Direction 0 at the first fixed vertex means A→x→B; direction 1 means B→x→A. At 16 vertices, the second fixed vertex beats both blocks and loses to x.

| p | Size of upper core | First interior | Second interior | Seam | First fixed direction |
|---:|---:|---|---|---|---:|
| 9,777,541 | 15 | {1,2,3} | {1,2,3} | {0} | 0 |
| 11,532,043 | 15 | {1,2,4} | {6,5,3} | {0,1} | 1 |
| 11,559,307 | 15 | {1,2,3} | {1,2,4} | {0,1} | 1 |
| 9,960,169 | 16 | {1,2,3} | {1,2,4} | {0} | 1 |

For the two first primes in their size tiers, the spine words `1000001110100111101110110` and `110001001111111001011100` realize p. Attach one apex to the transitive spine, bit 1 meaning the apex beats that site. If a is the last site before the apex and b the first after, the term is 2^(a−b−1) when a>b, and one iff b=a+1 when a<b, subject to bits 0 and 1. Include the empty side when the first bit is 1 or last bit is 0, respectively. This counts exactly; the alternate words `1001000100001101000111110` and `110001011000000011011100` give the same counts.

## Reproduction of the tagged finite test

```js
function H(A) {
 const n=A.length,Q=1<<n,E=new Float64Array(Q*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 for(let s=1;s<Q;s++)for(let t=s;t;t&=t-1) {
  const i=31-Math.clz32(t&-t),v=E[s*n+i];
  if(v)for(let w=A[i]&~s;w;w&=w-1) {
   const j=w&-w;E[(s|j)*n+31-Math.clz32(j)]+=v;
  }
 }
 return E.slice(-n).reduce((a,b)=>a+b,0);
}
const prime=p=>{if(p<2||!Number.isInteger(p))return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const ds=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?7-x:x));
const canonical=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(z=>z>=s);
function plus(A,M){return [...A.map((v,i)=>v|(M>>i&1?0:1<<A.length)),M];}
const B=14617687,P15=new Set(),P16=new Set(),small=new Set();
let count15=0,count16=0,min16=Infinity;
for(const a of [0,4])for(let b=0;b<8;b++)for(let m=1;m<127;m++)if(canonical(m)){
 const A=Array(14).fill(0);
 for(let i=0;i<7;i++)for(let j=0;j<7;j++){
  const d=(j-i+7)%7;
  if(ds[a].includes(d))A[i]|=1<<j;
  if(ds[b].includes(d))A[7+i]|=1<<(7+j);
  if(m>>d&1)A[i]|=1<<(7+j);else A[7+j]|=1<<i;
 }
 for(const M of [127,16256]){
  ++count15;
  const V=plus(A,M),h=H(V),p=h/7;
  if(!Number.isInteger(p))throw Error("rotation");
  if(p<=B&&prime(p))P15.add(p);
  if(3*h+1>14*B)continue;
  small.add(p);
  for(let c=1;c<7;c++){
   ++count16;
   const N=(c&1?127:0)|(c&2?16256:0)|(c&4?16384:0);
   const q=H(plus(V,N))/7;
   if(!Number.isInteger(q))throw Error("rotation");
   min16=Math.min(min16,q);
   if(q<=B&&prime(q))P16.add(q);
  }
 }
}
const sort=s=>[...s].sort((a,b)=>a-b).join(',');
if(count15!==576||count16!==192||min16!==9906467||
   sort(P15)!=='9777541,11532043,11559307'||sort(P16)!=='9960169'||
   sort(small)!=='2916837,2925261,2927013,2931275,2935969,2945119,2949445,2949849')
 throw Error("certificate");
```

The prime-orbit restriction is not a proof of the unrestricted Chan–Pak conjecture.
