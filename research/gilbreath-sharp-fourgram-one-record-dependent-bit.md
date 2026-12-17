# One record-dependent bit is sufficient at sharp Gilbreath width 13

Take positive half-gap words of length 13 with both four-letter ends and the complete directed four-gram inventory known. Work with wheel admissibility (different starting phases allowed). **Every record on which first failure is ambiguous has exactly two wheel-admissible words.** Hence one bit, comparing the ninth half-gap to a record-chosen threshold, is necessary in the worst case and sufficient. This complements the [fixed comparison obstruction](https://github.com/eliottcassidy2000/math/blob/649e26e04f7018fbcbe943f0a75ff92e29bbd917/research/gilbreath-sharp-fourgram-no-universal-comparison-address.md). It is not an upper bound for a single adjacent homogeneous comparison inside the triangle.

## Proof

A common prefix failing before depth 4 fixes the result for the whole record. Otherwise its first four entries are (1,2,4,v), v=6 or 8: the leading ones and wheels 3 and 5 force this, as in the [sharp width proof](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). The hidden multiset is determined: each hidden position occurs in exactly four inventory entries and the pinned contributions are fixed.

To certify the size of a live record with an ambiguity, take any pair of its distinct surviving words. Enumerate every permutation of the hidden five positions and every matching of the changed four-grams. Superimpose the four positions in every matched pair and glue equal positions with union-find. This gives a most-general equality template. Cancellations of symbolically unchanged grams preserve the legal matchings, because they contribute exactly the same submultiset. A valid pair must appear in a template that can pass each of the 3,5,7 wheels separately even when the starts are allowed to differ, so filter by those wheels *before* assigning/gathering numerical coarsenings of its equality classes. This leaves 45 templates for v=6 and 37 for v=8. Collapsing classes is exhaustive modulo numerical renaming: fix the four prefix symbols and, on visiting another symbolic class, assign it an existing value-symbol or the next new one.

For each symbolic coarsening, redo the 120 permutations of the five hidden slots with no wheel restriction and count distinct words having its record. No fiber exceeds three. All three-word fibers are of two types:
1. After the four-letter prefix, the next eight entries are v except for one outlier at zero-based position 6, 7, or 8 of the whole tape; the final entry is pinned. Each placement covers all residue classes mod 5 before the final entry, for any outlier residue.
2. After the prefix, the next eight entries are one of (a,v,a,a,v,a,v,a), (a,v,a,v,a,a,v,a), or (a,a,v,a,v,a,v,a), with a=4. Each covers all residue classes mod 3 before the final entry.

Both types are impossible even with separate starts. The replay verifies the exhaustive combinatorial reduction, classification, and small-prime obstruction with no upper limit on the gaps.

By the separate [fixed exact ninth-gap theorem](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md), the two words in a first-failure ambiguity have different ninth gaps. If their two recorded possibilities are u<w, ask whether the ninth half-gap exceeds u. This is a single binary answer at a fixed slot, whose *threshold* depends on the record. A general record-dependent comparison of nonadjacent gaps also suffices without using the ninth-gap theorem: two distinct permutations of the same numerical multiset cannot induce the same total preorder, so some two slots have different relative comparisons; choose whether the comparison is less, equal, or greater according to the two candidates. The sharp width witness makes zero reads insufficient. This entire result is for admissible offset words, not genuine consecutive-prime realizations.

```js

function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function shape(k,w){
 const idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k),out=new Map();
 for(const h of perm(H)){
  const B=idx.slice();for(let i=0;i<H.length;i++)B[H[i]]=h[i];
  const diff=idx.slice(0,w-k+1).filter(l=>B.slice(l,l+k).some((x,i)=>x!==l+i));
  if(!diff.length)continue;
  for(const g of perm(diff)){
   const parent=idx.slice();function root(x){while(x!==parent[x])x=parent[x];return x;}
   for(let i=0;i<diff.length;i++)for(let j=0;j<k;j++)parent[root(diff[i]+j)]=root(B[g[i]+j]);
   const mapping=new Map(),A=idx.map(i=>{const j=root(i);if(!mapping.has(j))mapping.set(j,mapping.size);return mapping.get(j);}),C=B.map(i=>A[i]);
   if(A[0]===A[1]||A.every((x,i)=>x===C[i]))continue;
   const key=A.join(",")+"|"+C.join(",");out.set(key,[A,C,mapping.size]);
  }
 }
 return [...out.values()];
}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}
const SH=shape(4,13).filter(([A])=>new Set(A.slice(0,4)).size===4);
for(const v of [6,8]){
 const seen=new Set;let triples=0;
 function key(a){return JSON.stringify([a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);}
 function visit(A,n,vals){
   if(vals.length<n){for(let i=0;i<=Math.max(...vals)+1;i++)visit(A,n,[...vals,i]);return;}
   const a=A.map(i=>vals[i]),id=key(a);if(seen.has(id))return;seen.add(id);
   const words=new Map;
   for(const h of perm(a.slice(4,9))){const b=[...a.slice(0,4),...h,...a.slice(-4)];if(key(b)===id)words.set(b.join(","),b);}
   if(words.size<3)return;
   if(words.size!==3)throw Error("larger record");
   triples++;
   for(const w of words.values()){
     const I=w.slice(4,12).map((x,i)=>x===3?-1:i+4).filter(i=>i>=0);
     const typeI=I.length===1&&I[0]>=6&&I[0]<=8;
     const typeII=[[2,3,2,2,3,2,3,2],[2,3,2,3,2,2,3,2],[2,2,3,2,3,2,3,2]].some(t=>t.join()===w.slice(4,12).join());
     if(!typeI&&!typeII)throw Error("unrecognized triple");
     const p=typeI?5:3;
     // Last gap is not needed. In type I only the outlier can be unknown.
     for(let o=0;o<p;o++){
       const numbers=[1,2,4,v];let s=0,m=1;
       for(let j=0;j<12;j++){s=(s+(typeI&&j===I[0]?o:numbers[w[j]]))%p;m|=1<<s;}
       if(m!==(1<<p)-1)throw Error("live triple");
     }
   }
 }
 const rows=SH.filter(q=>[3,5,7].every(p=>ad(...q,p,[1,2,4,v].map(t=>t%p),false)));
 if(rows.length!==(v===6?45:37))throw Error("shape count "+rows.length);
 for(const [A,B,n] of rows)visit(A,n,[0,1,2,3]);
 if(triples!==26)throw Error("triple census "+triples);
}
```
