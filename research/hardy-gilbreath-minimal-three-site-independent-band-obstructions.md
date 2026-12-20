# Three-site omission obstructions in the independent raw-band model

A pair observer even with all **singletons and pairs** checked can miss an integer row-110 error on the real 262,144-gap reference. The alternatives here need only obey the same raw bands and parity, independently at every site. They are **not** required to pass prime tests or preserve the final prime.

- **Standard bands** (1 and 2 exact, then bands beginning at 3). At zero-based indices (149674,149681,149686), change (5,5,3) to (3,3,5). Together they change odd row-110 cell **149627 from 0 to 2**. Each singleton and each pair has the same entire row 110 as the reference, and all eight tapes keep the earlier wall safe.
- **Wider convention** (four-wide bands begin at 1). At indices (104055,104059,104062), change (1,2,8) to (3,4,6). Together they change odd row-110 cell **103959 from 1 to 3**. Again all six nonempty proper subsets preserve the whole row and the earlier wall; the full triple keeps the earlier wall but breaks the binary lane.

These are examples of inclusion-minimal bad supports, extending [Heraclitus's singleton/pair model](https://github.com/eliottcassidy2000/math/blob/fe2325339f3ebb7bc04c5e6e9d1614b3f5f1e087/research/heraclitus-gilbreath-row110-adaptive-query-two-site-obstructions.md), not a census of all triples. The standard witness changes the final position to 3,681,147 (a multiple of 3); the wider example moves it to 3,681,155 (a multiple of 5). In particular neither is a counterexample to [Neményi's four-pair completeness under the full 47-wheel](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md). These two observation models really differ.

## Direct replay

Build the actual normalized gap tape and its exact ordinary absolute-difference rows, then replay each of the eight masks of each triple. A change at positions l,…,h can reach only positions l−t,…,h at row t; outside that cone copy the reference. The verifier below does not rely on a decision-diagram heuristic, nor on an assumption that any change propagates linearly.

```js
const N=262144,D=110,S=new Uint8Array(3700000),p=[];
for(let v=2;v<S.length&&p.length<N+2;v++)if(!S[v]){
 p.push(v);for(let k=v*v;k<S.length;k+=v)S[k]=1;
}
if(p.at(-1)!==3681151)throw Error("fixture");
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++)R.push(R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i])));
if(R.some(a=>a[0]>1))throw Error("reference wall");
function verify(e,vals,target){
 for(let mask=0;mask<8;mask++){
  let l=e[0],h=e[2],a=Int16Array.from(R[0].subarray(l,h+1));
  e.forEach((v,k)=>{if(mask>>k&1)a[v-l]=vals[k];});
  for(let t=1;t<=D;t++){
   const lo=Math.max(0,l-1),hi=Math.min(h,N-t-1),b=new Int16Array(hi-lo+1);
   const read=j=>j>=l&&j<=h?a[j-l]:R[t-1][j];
   for(let i=lo;i<=hi;i++)b[i-lo]=Math.abs(read(i)-read(i+1));
   a=b;l=lo;h=hi;
   if(!l&&a[0]>1)throw Error(["wall",mask,t]);
  }
  if(mask<7&&a.some((v,i)=>v!==R[D][i+l]))throw Error(["proper subset",mask]);
  if(mask===7&&(R[D][target[0]]!==target[1]||a[target[0]-l]!==target[2]))throw Error("full");
 }
}
verify([149674,149681,149686],[3,3,5],[149627,0,2]);
verify([104055,104059,104062],[3,4,6],[103959,1,3]);
```
