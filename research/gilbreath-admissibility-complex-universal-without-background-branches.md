# Every finite wheel-admissibility complex on a single longer prefix

The [four-way obstruction](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) and the [universal construction with always-present background branches](https://github.com/eliottcassidy2000/math/blob/f7e035c8ef5fa1d9bad966edf6a0eb87d6cc244c/research/gilbreath-wheel-admissibility-arbitrary-hereditary-patterns.md) start with one common short stem. There is a different universality when the common stem may be lengthened:

**Theorem.** Every downward-closed family of subsets of a finite (n)-element set that contains the empty set is exactly the jointly admissible family of (n) alternative full width-eight continuations to **one admissible common prefix**. No always-present parallel branch is needed. The first two blocks of the common prefix are the actual unscaled `(50,10)^4, 210^8`, with C=10,K=40 unchanged. All later blocks are full, and every local depth-eight first hit is exact on all the tapes. Every minimal forbidden subset can have a separate named obstructing prime; all undesignated wheels stay open for the entire family. This is synthetic admissibility.

## A background branch can be walked and unwound

At a prime p, start a full block of mark d at the common seam x. Its visited addresses are x, x+d, …, x+8d. Immediately follow it by a full block of mark −d modulo p. That second block visits **the same addresses in reverse** and returns to x modulo p. These are not negative physical gaps: the two positive marks are chosen in the prescribed classes, with each greater than twice its predecessor. Thus this two-block loop adds exactly one background branch's residue set to the common prefix, without moving the seam on that wheel. Any finite number of these loops can be inserted in series.

## Encoding the forbidden subsets

Let F run through the minimal forbidden sets of the desired family. Give F a distinct prime p_F>17+8|F|. The untouched two-block beginning has 17 offsets. At p_F, all possible full-block residues together cover the wheel because their first marked cell can reach every class. Choose an inclusion-minimal cover of the holes by full mark residues. Its size r_F is at least ceil((p_F−17)/8)>|F|.

Assign |F| members of this cover, one each, to the labels of F. The remaining r_F−|F| members go in the common prefix as the forward/reverse loops. At p_F every other optional label is stationary. The loop part and a subfamily of the reserved members fill the wheel exactly when **every** reserved member is present: any missing member has a private hole not covered by any of the others, including the loops. This uses only a minimal cover, not a disjoint tiling or a special prime progression.

Place all loops on B=max_F(r_F−|F|) shared slots, independently across primes, assigning a zero return and zero forward step for every unused slot. The common prefix has 2+2B blocks. Let J=17+16B+8n, an upper bound on physical addresses even when every branch is included. For all primes ≤J not assigned to a forbidden set, each inserted or optional mark is zero modulo p. At primes 2 and 5 this is automatic from E≡10 mod 40. At every other prime it is an independent constraint, compatible by CRT. Include every assigned prime in the congruence list. At p=3 all new full blocks are stationary, as required by the unit-filler rail.

For each full block choose E in the CRT class with E>2 times its predecessor; choose the optional last marks pairwise distinct in their unbounded progressions, each above twice the shared final mark. Thus E=10+40t with t≡2 mod 3 and positive t. The left-edge cone of length nine reads the old mark at depth zero and the mark difference at depth eight; all intermediate entries are zero except the original alternating predecessor's first difference, which is 40. The strict doubling rule gives each prescribed first exceedance. Every undesignated wheel through J sees just the original legal stem and stationary offsets. Above J, cardinality suffices. At each designated prime the prefix alone misses the private holes of its reserved branches, so the prefix itself is admissible.

## Why a bounded common prefix is a real restriction

With P physical gaps in the common prefix, n labelled optional blocks, and fixed width eight, the number of possible admissibility complexes is at most exp(O((P+n)²)). Indeed only primes up to P+1+8n matter. At each prime a reduction of the P prefix gaps, n marks and the common filler fixes the relevant address sets. The optional mask choices add at most a factor 2^n. Summing the log of the per-prime bounds yields O((P+n)²) by the elementary Chebyshev bound on the log primorial. On the other hand, any collection of middle-layer subsets can be chosen independently as minimal forbidden sets, giving at least 2^binom(n,floor(n/2)) complexes. Consequently any universal bound on P grows at least on the order of 2^(n/2)/n^(1/4). The loop construction does not claim an optimal worst-case prefix length. With a fixed 16-gap prefix and no background branches, unrestricted universality is impossible.

## Replay: two intersecting forbidden sets, no parallel backgrounds

The replay freezes the original actual gaps, places six forward/reverse pairs in the prefix, and checks all subsets of four optional continuations. The only minimal failures are {0,1} at 37 and {1,2,3} at 43. It also recomputes the first-hit cones directly on each physical tape.

```js
const N=4,base=[50,10,50,10,50,10,50,10,...Array(8).fill(210)].map(BigInt);
const targets=[[37,[0,1]],[43,[1,2,3]]];
const mod=(x,p)=>(x%p+p)%p;
const offsets=g=>{let out=[0n];for(const a of g)out.push(out.at(-1)+a);return out;};
const ps=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const A=offsets(base),seam=A.at(-1);
const menu=targets.map(([p,F])=>{
 const x=Number(seam%BigInt(p)), fixed=new Set(A.map(z=>Number(z%BigInt(p))));
 const marks=Array.from({length:p-1},(_,i)=>i+1);
 function fills(T){const s=new Set(fixed);for(const a of T)for(let i=1;i<=8;i++)s.add((x+i*a)%p);return s.size===p;}
 for(let i=marks.length-1;i>=0;i--){const t=marks.filter((_,j)=>i!==j);if(fills(t))marks.splice(i,1);}
 if(!fills(marks)||marks.length<F.length||marks.some((_,i)=>fills(marks.filter((_,j)=>i!==j))))throw Error("cover");
 return {p,F,B:marks.slice(F.length),vars:Array.from({length:N},(_,j)=>F.includes(j)?marks[F.indexOf(j)]:0)};
});
const B=Math.max(...menu.map(x=>x.B.length));
const P=ps(17+16*B+8*N);
function crt(residue){
 let x=10n,M=40n;
 for(const p of P){
  if(p===2||p===5)continue;
  const q=BigInt(p),w=BigInt(mod(residue(p),p));
  let i=0n;while((x+M*i)%q!==w)i++;x+=M*i;M*=q;
 }
 return [x,M];
}
function mark(fn,previous){
 const [x,M]=crt(p=>{const m=menu.find(z=>z.p===p);return m?fn(m):0;});
 const min=2n*previous;
 return x>min?x:x+M*((min-x)/M+1n);
}
const tape=[...base]; let previous=210n;
for(let i=0;i<B;i++)for(const sign of [1,-1]){
 previous=mark(m=>sign*(m.B[i]??0),previous);tape.push(...Array(8).fill(previous));
}
const vars=[];for(let j=0;j<N;j++)vars.push(mark(m=>m.vars[j],vars.at(-1)??previous));
const locations=offsets(tape),X=locations.at(-1);
for(let bits=0;bits<1<<N;bits++){
 const W=new Set();for(const p of P){
  const q=BigInt(p),seen=new Set(locations.map(z=>z%q));
  for(let j=0;j<N;j++)if(bits>>j&1)for(let x=1n;x<=8n;x++)seen.add((X+x*vars[j])%q);
  if(seen.size===p)W.add(p);
 }
 const want=menu.filter(m=>m.F.every(j=>bits>>j&1)).map(m=>m.p);
 if(String([...W])!==String(want))throw Error("complex "+bits);
}
for(const branch of vars){
 const g=[...tape,...Array(8).fill(branch)];
 for(let j=0;j<g.length-8;j+=8){
  let T=g.slice(j,j+9), h=T[0];for(let d=0;d<8;d++){
   if(T[0]>h)throw Error("early");
   T=T.slice(1).map((x,k)=>x>T[k]?x-T[k]:T[k]-x);
  }if(T[0]<=h)throw Error("late");
 }
}
if(B!==6)throw Error(B);
```
