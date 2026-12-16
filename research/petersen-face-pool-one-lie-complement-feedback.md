# Complement records save one feedback read on Petersen's projective faces

**Finite exact.** In the [six-face Petersen two-break model](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md), fixed reports need seven with one adversarial wrong answer. Under full feedback:

- If each *linear cut* can be queried at most once, the exact cost remains **seven**.
- If a selected face subset and its complement are distinct physical reports, each available at most once, the exact cost drops to **six**. The same lower bound holds even if arbitrary rereads are allowed.

Thus the difference is in the observation interface, not in whether the missing antipodal seam has been restored. A complement carries no new noiseless information but can supply one more independently faultable report. This contrasts with [shared physical-edge erasure on the Moore graphs](https://github.com/eliottcassidy2000/math/blob/e2b5849ace678f545aa7c06c98b0a0022e5edd31/research/shared-edge-cycle-randomized-one-erasure-exact-budget.md), where the same contact cannot provide a second physical report.

## State space and the five-read obstruction

The dual incidence graph is K6. Face syndromes of two distinct edges are exactly the even weight-two and weight-four vectors: incident edges give weight two, disjoint edges give weight four, and all such supports occur. Thus the syndrome space is a five-dimensional binary vector space with exactly one banned nonzero vector (the all-six vector). Pick coordinates sending that vector to 31. Every nonzero linear form has exactly two face subsets representing it, paired by complementation. Constant zero forms cannot help: when allowed, read a virtual zero and retain only the corresponding child, which still has to handle every admissible later error.

Follow the transcript of four zeros in any proposed five-read procedure. The four forms on this path have rank at most four. If rank is at most three, their common kernel has at least four points and includes an available nonzero syndrome. If rank is four, the four-bit report is surjective with two preimages per output; some nonzero allowed syndrome gives a word of weight one. Either way a nonzero input can still explain the four zeros using at most one lie. It can produce some fifth answer. The zero input can produce either fifth answer, having spent no lie on the first four. Thus five reads fail, with or without rereads.

## Exact replay for six versus seven

At each node, a and b are bit masks of syndromes compatible with zero and one lies used. For answer bit r, with corresponding truth mask R, the exact children are a intersect R and (b intersect R) union (a outside R). A node is resolved iff only zero or only nonzero worlds remain. For each available form, the recurrence requires both children to resolve. In the two-copy case u records forms seen and w forms seen twice. The first use can be realized by the representative not containing face six, the second by its complement. In the one-copy case, the mask u disallows any second use. The replay verifies every syndrome under every single fault position in the resulting six-read tree, and proves by exhaustive recursion that no six-read one-copy tree exists. The fixed seven-read Hamming bank gives both upper bounds at seven without any repeat.

```js
const hw=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const Q=Array.from({length:32},(_,q)=>Array.from({length:32},(_,i)=>i).reduce((x,i)=>x|(hw(i&q)<<i),0));
const mem=new Map();
function go(a,b,u,w,d){
 const n=a|b;
 if((n&1)===0||n===1)return -1;
 if(!d)return 0;
 if(d===1&&((a&1)!==0||(a&~1)!==0))return 0;
 const key=[a,b,u,w,d].join();
 if(mem.has(key))return mem.get(key);
 for(let q=1;q<=31;q++)if(!(w>>>q&1)){
  const r=Q[q],s=~r,v=u|(1<<q),z=w|(u&(1<<q));
  if(go(a&s,(b&s)|(a&r),v,z,d-1)&&go(a&r,(b&r)|(a&s),v,z,d-1)){
   mem.set(key,q);return q;
  }
 }
 mem.set(key,0);return 0;
}

const root=2147483647; // worlds 0,..,30; 31 is the all-six vector
if(go(root,0,0,0,5)!==0) throw Error("five under two copies");
if(go(root,0,0,0,6)<=0) throw Error("no six-read tree");
for(let x=0;x<=30;x++) for(let fault=0;fault<=6;fault++){
 let a=root,b=0,u=0,w=0,d=6;
 while(true) {
   const q=go(a,b,u,w,d);
   if(q<0){if(Boolean((a|b)&1)!==(x===0))throw Error("wrong verdict");break;}
   if(q===0||((w>>>q)&1))throw Error("invalid query");
   w|=u&(1<<q);u|=1<<q;
   const bit=hw(x&q)^Number(fault===7-d);
   const r=bit?Q[q]:~Q[q];
   [a,b]=[a&r,(b&r)|(a&~r)];d--;
 }
}
mem.clear();
// In the one-copy interface, maintain w=u, not just the twice-used mask.
// The adaptation below enforces this in every child.
function one(a,b,u,d){
 const n=a|b;
 if((n&1)===0||n===1)return -1;
 if(!d)return 0;
 if(d===1&&((a&1)!==0||(a&~1)!==0))return 0;
 const key=[a,b,u,d].join();
 if(mem.has(key))return mem.get(key);
 for(let q=1;q<=31;q++)if(!(u>>>q&1)){
  const r=Q[q],s=~r,v=u|(1<<q);
  if(one(a&s,(b&s)|(a&r),v,d-1)&&one(a&r,(b&r)|(a&s),v,d-1)){
   mem.set(key,q);return q;
  }
 }
 mem.set(key,0);return 0;
}

if(one(root,0,0,6)!==0) throw Error("six under one copy");
```

No implication for actual Collatz descent or degree-57 Moore existence. This tests the distinction between a new physical report and a new noiseless linear form.
