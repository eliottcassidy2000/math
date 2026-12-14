# The exceptional 23 test needs 18 guarded slots for one erasure, 24 for any number

At depth 38 in the two-hot normalized-gap model (digits 0–H, at most two digits ≥4, H=8 or 9), test the ordinary complete offset list at 3,5,7,11,13,17,19. Of the nonbinary words exactly four survive, the same four for both caps. Each exhausts precisely 23 among all primes. This includes reversal as distinct.

Now **only the 23 test** has erasures: other prime tests are intact, and an observer chooses a fixed set of slots to protect before seeing which of the four words occurred. The minimum size of that protected set is **18** against one adversarial erasure, and **24** against two, or indeed against erasing every unprotected slot. With the word known, 23 protected offsets, one representative per residue, suffice for arbitrary erasures.

The model and replay use the [atlas wheel omission](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21) and [hard prime-23 witness](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290). [The static wheel classification](https://github.com/eliottcassidy2000/math/commit/9d72eaa268978f26386983ba44af65e6ffd75730) keeps prime choices variable; the [shared missing-offset model](https://github.com/eliottcassidy2000/math/commit/3afd1bcb2b56e3efe93dddde6ff4a0df40b57c74) erases from every prime simultaneously. Neither is the fault model here. In particular this is not a robust cutoff for the shared-offset model or a result about consecutive primes or Gilbreath’s prime-3 edge.

## Certificate

There are 40 offsets indexed 0–39. Use half offsets, adding g+1; multiplication by two does not change coverage modulo an odd prime. The four survivor words are:

- `010132122322212021087012310123222123101`: singleton slots 1, 2, 5, 7, 9, 11, 12, 29, 31, 38
- `210132122322212021087012310123222123101`: singleton slots 1, 2, 5, 7, 11, 12, 29, 31, 38
- `101321222321013210780120212223221231010`: singleton slots 1, 8, 10, 27, 28, 30, 32, 34, 37, 38
- `101321222321013210780120212223221231012`: singleton slots 1, 8, 10, 27, 28, 32, 34, 37, 38

The protected set must meet every residue fiber of size ≤ the erasure budget, for each of the four words: otherwise an adversary can erase that entire fiber, and conversely erasing a fiber is the only way to destroy a veto. Exactly **18** slots are forced by singleton fibers, namely {1, 2, 5, 7, 8, 9, 10, 11, 12, 27, 28, 29, 30, 31, 32, 34, 37, 38}. After discarding all fibers already hit by those slots, the residual fibers are:

- Pairs: four disjoint two-leaf stars, with centers 26 (leaves 3,4), 13 (35,36), 16 (21,22), 23 (17,18), and isolated edges {15,20} and {19,24}.
- Triples: {0,19,24} and {15,20,39}; each contains one of the isolated edges above.
- No larger unhit fibers.

A minimum cover uses the four centers and one endpoint from each isolated edge; all four such choices protect against arbitrary erasures. The two triples add no cost. Under a one-erasure budget, the singleton union alone is necessary and sufficient.

## Exhaustive replay

Each eligible word with a nonbinary apex at depth ≥5 has at least one nonbinary proper one-end parent. Use its left parent when nonbinary; otherwise use the right parent. Build length-five seeds by appending, then append or prepend subject to this ownership rule. Offset nonexhaustion, the digit cap and the quota are hereditary for subwords. Rotating the residue mask for a prepend is just translation of the previous offsets before adjoining zero. Nodes including the empty seed: **615,502 and 1,100,460** for caps 8 and 9. No cutoff or random sampling is used. The final full mask test need not check primes >40 since there are only 40 offsets.

```js
function census(H,K,D,ps,accept=()=>{}){
 const L=Array.from({length:D+2},()=>new Uint8Array(D+2)),R=Array.from({length:D+2},()=>new Uint8Array(D+2));
 const M=L.map(()=>new Uint32Array(ps.length)),E=L.map(()=>new Uint8Array(ps.length)),F=ps.map(p=>2**p-1),S=ps.map(p=>Array.from({length:H+1},(_,g)=>(g+1)%p));
 const hist=Array(D+2).fill(0); M[0].fill(1);
 function go(n,h,w){
  hist[n]++;if(n===D+1){accept(w);return}
  for(let g=0;g<=H;g++){
   const k=h+(g>=4);if(k>K)continue;
   both:for(let left=0;left<=(n>=5?1:0);left++){
    const A=left?L:R,B=left?R:L,C=A[n+1],a=A[n];
    C[0]=g;for(let j=0;j<n;j++)C[j+1]=Math.abs(C[j]-a[j]);
    if(n>=4&&(C[n]<2||(left&&C[n-1]>=2)))continue;
    for(let j=0;j<ps.length;j++){
     const p=ps[j],s=S[j][g],e=(E[n][j]+s)%p,m=M[n][j];
     const z=left?1|(((m<<s)|(m>>>(p-s)))&F[j]):m|(1<<e);
     if(z===F[j])continue both;
     M[n+1][j]=z;E[n+1][j]=e;
    }
    B[n+1].set(B[n].subarray(0,n));B[n+1][n]=C[n];
    go(n+1,k,left?g+w:w+g);
   }
  }
 }
 go(0,0,"");return hist;
}
function check(w,H,K){
 let r=[...w].map(Number),s=0,pos=[0];if(r.some(g=>g>H)||r.filter(g=>g>=4).length>K)throw Error("type "+w);
 for(const g of r)pos.push(s+=g+1);
 while(r.length>1)r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));
 const F=[2,3,5,7,11,13,17,19,23,29,31,37].filter(p=>new Set(pos.map(x=>(2*x)%p)).size===p);
 return [w.length-1,r[0],F];
}
const expected = ["010132122322212021087012310123222123101","210132122322212021087012310123222123101","101321222321013210780120212223221231010","101321222321013210780120212223221231012"];
const fixed = [1,2,5,7,8,9,10,11,12,27,28,29,30,31,32,34,37,38];
for (const [H,nodes] of [[8,615502],[9,1100460]]) {
 const words=[];
 const hist=census(H,2,38,[3,5,7,11,13,17,19],w=>words.push(w));
 if(hist.reduce((a,b)=>a+b,0)!==nodes || words.sort().join()!==expected.slice().sort().join())throw Error("census");
 if(words.some(w=>JSON.stringify(check(w,H,2))!=="[38,2,[23]]"))throw Error("full prime set");
 const fibers=words.flatMap(w=>{
  const bins=Array.from({length:23},()=>[]);let s=0;bins[0].push(0);
  for(const [i,g] of [...w].entries()){s+=Number(g)+1;bins[s%23].push(i+1);}return bins;
 });
 const single=[...new Set(fibers.filter(q=>q.length===1).flat())].sort((a,b)=>a-b);
 if(single.join()!==fixed.join())throw Error("singleton union");
 const left=[...new Set(fibers.filter(q=>q.every(i=>!single.includes(i))).map(q=>q.join(",")))].sort();
 if(left.join(";")!=="0,19,24;13,35;13,36;15,20;15,20,39;16,21;16,22;17,23;18,23;19,24;3,26;4,26")throw Error("fiber census");
 console.log(H, words.length, left);
}
```
