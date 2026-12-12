# The Paley apex code recovers every irreducible cubic

December 12, 2026. **For every finite field F_q with q≡3 mod 4, the source/sink word from all q marked base-field vertices uniquely determines the monic irreducible cubic.** For two different cubics the Hamming distance between their words is exactly a genus-two Frobenius read. This extends [Cauchy's eight-word decoder over F₃](https://github.com/eliottcassidy2000/math/blob/be8196659dedc56160fb3efad98f2778f7b3e932/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md) and uses the same physical four-vertex extensions as [the single-cubic elliptic trace](ramanujan_catalan_seam64_tiling_symmetry_frobenius4_in27_20261212.md).

## One curve counts weights; two cubics give a second curve that counts distance

For a monic irreducible cubic f, write W_f(c)=χ(−f(c)) at each c in F_q, where χ is the quadratic character. This is +1 for a source and −1 for a sink to the root triangle in Paley(q³): the norm of r−c is −f(c) for a root r. Keep the names c on the tags. A single word's weight difference is the elliptic trace of y²=f(x).

For distinct monic irreducibles f,g the two signs disagree at exactly the c for which χ(f(c)g(c))=−1. The smooth projective curve C: y²=f(x)g(x) has genus two (squarefree sextic) and has two rational points at infinity (monic leading coefficient). Consequently
```text
q−2 d(W_f,W_g) = sum_c χ(f(c)g(c)) = −1−a_q(C),
d(W_f,W_g) = (q+1+a_q(C))/2.
```
Here a_q(C)=q+1−#C(F_q). [Weil's bound](https://math.mit.edu/~drew/conm487-9529.pdf#page=4) gives |a_q(C)|≤4√q, so the distance is at least (q+1−4√q)/2. This is positive for q≥19. The only smaller odd field orders congruent to 3 modulo 4 are 3,7,11; their exhaustive comparison, with 8,112,440 cubics respectively, finds no collisions. This proves the assertion at every such field order, not only primes.

## Which tags can be removed?

The exact small-field replay gives:

| q | Monic irreducibles | Minimum distance | Minimum number of fixed named tags |
|---:|---:|---:|---:|
| 3 | 8 | 1 | 3 |
| 7 | 112 | 1 | 7 |
| 11 | 440 | 1 | 11 |
| 19 | 2,280 | 3 | 17 |

For 3,7,11, a pair differs in one place; translation of the polynomial moves the differing place to any chosen tag. Thus every tag is individually necessary. At 19 any two erasures are safe, but **every** three-tag erasure causes a collision. To verify the last assertion, mark each exact difference support of a pair. An erasure mask is bad iff it contains some marked support. An OR subset transform finds all bad masks, leaving exactly 171 largest safe erasures, all pairs, and no safe mask of size three or more. This also shows all 969 three-element supports are realized by a distance-three pair. It does not claim all larger finite fields require a density-one bank.

In fact, for large q, a short bank suffices. Let M=(q³−q)/3 count the cubics and ρ=(q−1+4√q)/(2q). A random list of k tags, independently with replacement, misses any fixed pair with probability at most ρ^k. If binom(M,2)ρ^k<1 there is a separating bank of at most k distinct tags (repeated tags can simply be removed). Thus at most (6+o(1))log₂q named tags suffice, while at least log₂M=(3+o(1))log₂q are necessary by counting. The optimal logarithmic constant remains open. These are reads of named marked vertices, not invariants of an unmarked tournament or of a splitting field alone.

## Replay

Node.js, 2,700,884 pair comparisons. Each polynomial is enumerated once and kept exactly when it has no base-field root. The subset transform tests all possible fixed erasure sets, not just an affine sample.

```js

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const hist=[];let pairs=0;
for(const p of [3,7,11,19]){
 const qr=new Set(Array.from({length:p-1},(_,x)=>(x+1)**2%p));
 const L=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  let m=0,ok=true;
  for(let x=0;x<p;x++){
   let v=(((x+a)*x+b)*x+c)%p;
   if(!v){ok=false;break;}if(qr.has(v))m|=1<<x;
  }
  if(ok)L.push({a,b,c,m});
 }
 if(L.length!==(p**3-p)/3)throw Error("irreducible count");
 const bad=new Uint8Array(1<<p);const fibers=new Map();for(let f of L){if(!fibers.has(f.m))fibers.set(f.m,[]);fibers.get(f.m).push([f.a,f.b,f.c]);}
 let d=p, coll=0;const ex=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
  const r=L[i].m^L[j].m;bad[r]=1;const k=pc(r);d=Math.min(d,k);if(k===0)coll++;pairs++;
 }
 const dh={};for(let f of fibers.values())dh[f.length]=(dh[f.length]??0)+1;
 for(let [m,f] of fibers)if(f.length>1){ex.push([m,f]);break;}
 for(let t=1;t<bad.length;t*=2)for(let a=0;a<bad.length;a++)if(a&t)bad[a]|=bad[a^t];
 let erase=-1,nBank=0,witness=0;
 for(let a=0;a<bad.length;a++)if(!bad[a]){
  let v=pc(a);if(v>erase){erase=v;nBank=0;witness=a;}if(v===erase)nBank++;
 }
 console.log({p,erase,nBank,witness:Array.from({length:p},(_,i)=>i).filter(i=>witness>>i&1)});
 const D=L.filter(f=>f.a===0),dep=new Set(D.map(f=>f.m));
 const x=[p,L.length,fibers.size,d,coll,dh,ex,D.length,dep.size];hist.push(x);
}
console.log(pairs,hist);
```
