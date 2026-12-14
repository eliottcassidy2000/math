# A two-successor collar audit for the skipped-history obstruction

[The 251→257 witness](https://github.com/eliottcassidy2000/math/blob/081afd3d450af2e1bb9e8ac395b41fad30a79602/research/gilbreath_small_log_squared_skipped_history_exact_251_257_20261214.md) shows that a genuine final successor cannot by itself replace genuine history. Here is an expanded finite search and a marked mod-8 distinction. No all-depth collar claim is made.

Keep the true prime prefix through 47, the same label positions modulo 8 as the actual prime tape, and the cap (11/8)·log² p on all new gaps from p. Require every wall before failure to be 1 and the first anomalous wall to be congruent to 1 modulo 4. Search at most **41 labels** with at least one genuine immediate successor at the end. The exact tree has **546,405 unit-wall states** and exactly **two** witnesses:

* The archived 24-label witness, ending in …,223,251,257.
* The same tape through 251, then 281,313,317. Length 26, last apex 5, and 313→317 is a genuine prime successor.

Both have **exactly one** genuine terminal successor transition: their penultimate previous label skips true primes. Thus two successive genuine terminal transitions exclude all failure in this bounded family. This is not claimed for arbitrary prefixes, caps, or lengths.

The two witnesses first disagree with the true *interior* mod-8 chart at different depths. For the 24-label one, depth 2 at zero-based horizontal position 21 reads 22 instead of 2. For the 26-label one, depth 4 at position 12 reads 6 instead of 2; it passes every interior mod-8 comparison through depth 3. Hence guarding the top residues and the next three difference rows is insufficient even in this finite regime. This is distinct from requiring the entire chart to agree modulo 8. Searching with every top label instead matched modulo 16 finds 40 unit-wall states and no witness. The termwise mod-8 hypothesis alone keeps the interior chart mod 4, because all interior folds are on even inputs. The wall mod 4 is guarded explicitly by the unit prefixes and the final anomalous residue.

## Replay

```js
const lim=5000,S=new Uint8Array(lim),P=[];
for(let i=2;i<lim;i++)if(!S[i]){
 P.push(i);for(let j=i*i;j<lim;j+=i)S[j]=1;
}
const step=(D,g)=>{const E=[g];for(const a of D)E.push(Math.abs(E.at(-1)-a));return E;};
const bound=p=>{
 let a=1,e=0;while(2*a<=p){a*=2;e++;}
 function f(x){let z=0,j=x;for(let k=0;k<24;k++){z+=2*j/(2*k+1);j*=x*x;}return z;}
 const v=f((p-a)/(p+a))+e*f(1/3);
 const lo=Math.floor((11/8)*(v-1e-10)**2),hi=Math.floor((11/8)*(v+1e-10)**2);
 if(lo!==hi||p+hi>=lim)throw Error("cap");
 return lo;
};
const cache=new Map;
function cap(p){if(!cache.has(p))cache.set(p,bound(p));return cache.get(p);}
let D=[];for(let i=1;i<15;i++)D=step(D,P[i]-P[i-1]);
function search(M){
 const tape=P.slice(0,15), hits=[];let visits=0;
 function go(k,d,s){
  visits++;const i=tape.length;if(i===41)return;
  const g=cap(P[k]);
  for(let j=k+1;j<P.length&&P[j]-P[k]<=g;j++)if(P[j]%M===P[i]%M){
   const E=step(d,P[j]-P[k]),w=E.at(-1),q=j===k+1?s+1:0;
   tape.push(P[j]);if(w===1)go(j,E,q);else if(w%4===1&&q)hits.push([tape.slice(),w,q]);tape.pop();
  }
 }
 go(14,D,14);return{visits,hits};
}
const A=search(8),B=search(16);
const common=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,83,109,139,167,193,223,251];
if(A.visits!==546405||B.visits!==40||B.hits.length||JSON.stringify(A.hits)!==
 JSON.stringify([[common.concat(257),5,1],[common.concat(281,313,317),5,1]]))throw Error("census");
function first(t){
 let a=P.slice(0,t.length),b=t.slice();
 for(let d=0;a.length;d++){
  for(let i=1;i<a.length;i++)if((a[i]-b[i])%8)return[d,i,a[i],b[i]];
  const f=x=>x.slice(1).map((z,j)=>Math.abs(z-x[j]));a=f(a);b=f(b);
 }
}
if(A.hits.map(([t])=>first(t).join()).join(";")!=="2,21,2,22;4,12,2,6")throw Error("observer");
console.log(A.visits,A.hits,B.visits);
```

The bracket follows from the same atanh series as the original audit: arguments at most 1/3, tail at most 2·(1/3)^49/(49(1−1/9)) per series; the deliberately generous 10⁻¹⁰ padding also dominates roundoff in this checked prime range. No tie of integer caps occurs in the replay.
