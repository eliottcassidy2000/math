# Sharp one-block conflict sizes for four A tapes and one C tape

Among wider placements of the unchanged five tape types **A,A,A,A,C** in any order, the maximum size of a minimal forbidden set *entirely inside a single block* is exactly **5 in A**, or **4 in C**. The restriction to one block is essential: [distributed holes achieve a ten-hole conflict](https://github.com/eliottcassidy2000/math/blob/c6add880432c6baf2b80c8e7fc68eff11fe2caf1/research/shannon-gilbreath-ten-hole-conflict-on-five-fixed-tapes.md). This also sharpens the [four-hole one-A construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6744ca502fbe431e3997a08c5c8ff7ec8523758c/abstract-concepts/gilbreath-five-original-tapes-forbidden-four.md).

- **One A:** offsets 58,82,142,150,162; use seam prime 103 and digits (0,53,34,51,13), in order A,A,A,A,C with holes in the first block.
- **One C:** offsets 12,42,168,200; use seam prime 73 and digits (0,47,60,71,16), with digit 0 measured at C and the four other digits belonging to A tapes. This is a mod-73 coordinate list, not the physical start order. The replay gives disjoint ordered lifts.

Every proper subset passes every prime; all selected holes together fill the specified wheel. These are residue obstructions, not assertions of prime occurrences. No minimum spread is claimed.

## Why the upper bounds test every placement, not just one lift family

For a minimal conflict with at least two holes in the carrier, each hole must already be individually admissible with its own tape alone. Enumerating the few positions in that tape gives precisely
```
A: 58,82,142,150,162,190,288
C: 12,42,168,200,228,240.
```
There is no issue from untested large primes here: at most 48 positions are involved in the individual condition. Of all subsets of these lists, the only possible local saturation of the unshifted carrier is at 29 for A, and then the local saturation needs only two holes. That is an automatic proper-subset obstruction for the sizes checked, so those candidates cannot be true minimal conflicts. There is no such saturation for C.

For a size-k minimal conflict there is a witnessed prime p≤235+k. Its k selected holes must be distinct mod p and must be the **entire complement** of the translated 235 marks. Otherwise deleting at least one hole leaves a filled wheel. Normalize the carrier's shift to zero. At p fix the hole complement, list each allowed translate of each other tape that avoids it, try one distinguished last translate, then solve exact bitmask cover of the residual target with the three still available A translates. Branching on any uncovered residue is exhaustive. A simple capacity pruning bound is the largest number of currently uncovered residues one available translate hits, times the remaining number of slots. The upper certificate allows repeated shift digits and every ordering at the modular stage, so no possible placement is missed.

The search rejects size 7 and 6 for an A carrier and size 6 and 5 for a C carrier. Given feasible digits at the seam and a locally admissible enlarged carrier, for each other p≤235+k choose a free carrier residue and align one free residue of every other tape to it. CRT combines those local lifts, and adding ordered multiples of the modulus separates the tapes. Thus the positive certificates are actual offset boards with all required other-prime checks, not merely the outcome of a one-prime search.

## Mechanism and replay

The [minimum-conflict census](https://github.com/eliottcassidy2000/math/blob/1433024f52b06c2a0652af1b5481c3dab52640af/research/weil-gilbreath-five-block-minimal-roughness-hypergraph.md) names the missing residues behind a forbidden subset; here the same map yields a finite exact-cover upper test with unknown shifts. The [shorter eight-hole lift](https://github.com/eliottcassidy2000/math/blob/2e8f0a4659dcfb5b0ca42bf920eec70616941785/research/riemann-gilbreath-eight-hole-conflict-shorter-lift.md) separates minimizing integer spread from proving residue compatibility. The [mark/guard atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b771bb6684165f8d4bdab765e9cffa85760df072/abstract-concepts/shared-hole-fences-local-star-vs-global-core.md) cautions that this saturation proof for selected holes does not certify bounded composite factors at all other holes.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];

function search(X,carrier){

const A=X[carrier], C=carrier===0?X[2]:X[0];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const cf=(xs,p)=>new Set(xs.map(x=>x%p)).size===p;
const U=Array.from({length:A.at(-1)-1},(_,i)=>i+1).filter(x=>!A.includes(x)&&P.every(p=>!cf([...A,x],p)));
const bit=i=>1n<<BigInt(i);
const pc=m=>{let n=0;for(;m;m&=m-1n)n++;return n;};
const obs=[];
for(let n=U.length;n>=2;n--){
 let checks=0;
 for(let flag=1;flag<1<<U.length;flag++){
  const H=U.filter((_,i)=>flag>>i&1);if(H.length!==n)continue;
  const obstruction=P.filter(p=>cf([...A,...H],p));
  for(const p of P){
   if(p>235+n||obstruction.some(q=>q!==p))continue;
   const F=bit(p)-1n, mask=(xs,s)=>xs.reduce((m,x)=>m|bit((x+s)%p),0n);
   const own=mask(A,0), want=mask(H,0);
   if((own&want)||pc(want)!==n)continue;
   const make=xs=>Array.from({length:p},(_,s)=>[mask(xs,s),s]).filter(([m])=>!(m&want));
   const As=make(X[0]),Cs=make(C),T=F^want;
   if((As.reduce((m,a)=>m|a[0],0n)|Cs.reduce((m,a)=>m|a[0],0n))!==T)continue;
   const cache=new Map(), L=Array.from({length:p},(_,j)=>As.filter(a=>a[0]&bit(j)));
   function fetch(left,b){
    if(!left)return [];
    if(!b)return null;
    const key=(left<<2n)|BigInt(b);if(cache.has(key))return cache.get(key);
    if(Math.max(...As.map(a=>pc(left&a[0])))*b<pc(left)){cache.set(key,null);return null;}
    let q=null;
    for(let j=0;j<p;j++)if(left&bit(j)&&(!q||L[j].length<q.length))q=L[j];
    for(const [m,s] of q??[]){const g=fetch(left&~m,b-1);if(g){const v=[s,...g];cache.set(key,v);return v;}}
    cache.set(key,null);return null;
   }
   for(const [z,s] of Cs){
    checks++;const v=fetch(T&~(own|z),3);
    if(v){while(v.length<3)v.push(0);return {U,obs,found:{n,p,H,shifts:[0,...v,s],checks,obstruction}};}
   }
  }
 }
 obs.push({n,checks});
}
return {U,obs};
}

function certify(X,w,sol) {
 const B=w.map((j,i)=>i===0?[...X[j],...sol.H]:X[j]);
 const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
 const Q=Array.from({length:235+sol.n-1},(_,i)=>i+2).filter(prime);
 const shifts=w.map(()=>0n);let M=1n;
 for(const p of Q){
  const pp=BigInt(p);
  const safe=S=>Array.from({length:p},(_,i)=>i).find(r=>!S.some(x=>x%p===r));
  const S=p===sol.p?sol.shifts:B.map(A=>(safe(B[0])+p-safe(A))%p);
  if(S.some(x=>!Number.isInteger(x)))throw Error("other local obstruction");
  for(let i=0;i<w.length;i++)while(shifts[i]%pp!==BigInt(S[i]))shifts[i]+=M;
  M*=pp;
 }
 const order=w[0]===0?[0,1,2,3,4]:[1,2,3,4,0];
 const starts=Array(w.length);
 for(let j=0;j<order.length;j++){
  const i=order[j];starts[i]=shifts[i]+BigInt(j)*M;
 }
 const h=sol.H.map(x=>starts[0]+BigInt(x));
 const marks=w.flatMap((t,i)=>X[t].map(x=>starts[i]+BigInt(x)));
 const obs=S=>Q.filter(p=>new Set(S.map(z=>z%BigInt(p))).size===p);
 if(String(obs([...marks,...h]))!==String(sol.p)||h.some((_,i)=>obs([...marks,...h.filter((_,j)=>i!==j)]).length))throw Error("CRT conflict");
 return {starts:starts.map(String),span:String(starts[order.at(-1)]-starts[order[0]])};
}

const A=search(X,0),C=search(X,2);
if(JSON.stringify(A)!=="{\"U\":[58,82,142,150,162,190,288],\"obs\":[{\"n\":7,\"checks\":0},{\"n\":6,\"checks\":1768}],\"found\":{\"n\":5,\"p\":103,\"H\":[58,82,142,150,162],\"shifts\":[0,53,34,51,13],\"checks\":6,\"obstruction\":[]}}"||JSON.stringify(C)!=="{\"U\":[12,42,168,200,228,240],\"obs\":[{\"n\":6,\"checks\":669},{\"n\":5,\"checks\":6593}],\"found\":{\"n\":4,\"p\":73,\"H\":[12,42,168,200],\"shifts\":[0,47,60,71,16],\"checks\":1,\"obstruction\":[]}}")throw Error("optimality census");
for(const [w,v] of [[[0,0,0,0,2],A],[[2,0,0,0,0],C]]){
 const U=v.U, ao=X[w[0]];
 const bad=Array.from({length:241},(_,i)=>i+2).filter(p=>{
  for(let j=2;j*j<=p;j++)if(p%j===0)return false;
  return new Set([...ao,...U].map(x=>x%p)).size===p;
 });
 if(String(bad)!==(w[0]===0?"29":""))throw Error("local obstructions");
 if(bad.some(p=>p-new Set(ao.map(x=>x%p)).size>=v.found.n))throw Error("intrinsic conflict size");
 certify(X,w,v.found);
}

```
