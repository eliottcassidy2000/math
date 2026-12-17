# A deterministic switch reaches the systematic incidence bound at any fixed fan-in

Fix maximum XOR fan-in w≥2, target distance k+1, and m named flags. Require every direct coordinate read. For

    m > (2w−1)(1+k(w−1)),

the exact minimum bank size is **m+ceil(mk/w)**. No congruence on m or field structure is needed. The bound is linear in k for fixed w. The [sharp three-local incidence range](https://github.com/eliottcassidy2000/math/blob/6cd7c9b7053ff6c90df43291b3fa07c14dcb7863/research/gilbreath-systematic-three-local-full-incidence-range.md) has a better threshold for w=3; the switching proof works for all w.

More generally, a list of nonnegative requested degrees with maximum Δ and total S can be packed in exactly ceil(S/w) linear checks (at most one check per pair of names) whenever

    S > Δ(2w−1)(1+Δ(w−1)).

This version can repair a nonuniform degree deficit using a separate pool; it does not promise disjointness from arbitrary pre-existing checks.

## Start with the correct degree inventory and repair it in place

Make a bag containing each flag as many times as its prescribed degree. Put the bag into rows of size w, except possibly one shorter row. Think of a switch as exchanging one slot of each of two rows: every named degree and every row size stays fixed.

First remove repeated names *within* a row. For a duplicate x in E, switch one occurrence with any slot of a row disjoint from E. The total number of slots in rows touching any name of E is at most w²Δ. Our assumption is stronger, so a disjoint row exists. Exchanging reduces the sum of within-row duplicate pairs and never creates a duplicate in either row.

Now all rows are sets. Let N[x] be x and all names currently appearing with it in some row; |N[x]|≤1+Δ(w−1). If E contains a repeated pair involving x, exclude these destination slots:

1. Any slot in a row that meets N[x]. This excludes at most wΔ(1+Δ(w−1)) slots.
2. Any slot whose own name belongs to N[z] for some z∈E other than x. This excludes at most (w−1)Δ(1+Δ(w−1)) slots.

By the strict inequality some slot remains, with name y in a row F. The rows are disjoint because E⊆N[x]. Swap x and y. Every resulting pair x–v in F was absent before, and every resulting pair y–z in E was absent before. These two lists of pairs are disjoint; no other pair changes except by deletion. The old repeated pair with x loses one occurrence. Thus the integer excess Σ_(unordered pairs) max(0,multiplicity−1) strictly decreases. This deterministic rule terminates with the same named degrees and row sizes and no repeated pair. It needs at most the initial duplicate excess plus the initial pair excess in switches.

## Distance and sharpness

Taking every prescribed degree equal to k gives the claimed size threshold. Any s changed flags contribute k s incidences to extra rows. Passing to parity loses at most s(s−1), because a row with j changed flags loses at most 2 binom(j,2), and every pair occurs at most once. Direct reads add s. For 1≤s≤k, s(k+2−s)≥k+1; for s≥k+1 the direct part suffices. A singleton attains k+1 and forces at least k extra incidences in any bank, so no bank smaller than m+ceil(mk/w) works.

For w=4 and distance six, this gives every m≥113, regardless of divisibility. In particular at m=113 the exact budget is 255 reads. The smaller optimized 24-flag example is not inferred from this bound. As with the other Gilbreath readout results, no statement about where the toll occurs or what the prime wall does follows.

## Archive connections

- [Optimal marked transversal deletions](https://github.com/eliottcassidy2000/math/blob/fb3c325560531424b2475d6d9190d53ae8147f4d/research/systematic-transversal-bank-optimal-marked-deletions.md): there the untouched rows are preserved; switching instead preserves names and row sizes, and gains arbitrary m.
- [Physical deficit graphic sums](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md): the compatibility screen is again local and named, but here the defect is duplicate pairs rather than an unresolved diagonal.
- [Lonely Runner strided bank exact transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md): transfer of the physical test matters beyond a count on registers; the present switches preserve each physical flag's incidence count exactly.

## Executable construction and checks

The replay verifies 135 banks and 37,720 pair-repair switches near the sufficient threshold. It verifies exact degrees and pair uniqueness rather than enumerating all binary inputs.

```js
function build(m,w,k){
 if(m<=(2*w-1)*(1+k*(w-1)))throw Error("size");
 const pool=Array.from({length:m*k},(_,i)=>i%m),R=[];
 for(let i=0;i<pool.length;i+=w)R.push(pool.slice(i,i+w));
 const swap=(i,a,j,b)=>{const x=R[i][a];R[i][a]=R[j][b];R[j][b]=x};
 let merges=0, switches=0;
 for(let i=0;i<R.length;i++)for(let a=0;a<R[i].length;a++){
   if(R[i].indexOf(R[i][a])===a)continue;
   const s=new Set(R[i]);const j=R.findIndex(T=>T.every(y=>!s.has(y)));
   if(j<0)throw Error("phase one");swap(i,a,j,0);merges++;
 }
 const A=Array.from({length:m},()=>new Map);
 function edge(x,y,sign){
  for(const [u,v] of [[x,y],[y,x]]){let n=(A[u].get(v)||0)+sign;if(n)A[u].set(v,n);else A[u].delete(v)}
 }
 function update(T,sign){for(let a=0;a<T.length;a++)for(let b=0;b<a;b++)edge(T[a],T[b],sign)}
 for(const T of R)update(T,1);
 for(let i=0;i<R.length;i++)for(;;){
  const E=R[i];let a=E.findIndex(x=>E.some(z=>(A[x].get(z)||0)>1));if(a<0)break;
  const x=E[a],badx=new Set([x,...A[x].keys()]),bady=new Set;
  for(const z of E)if(z!==x){bady.add(z);for(const v of A[z].keys())bady.add(v);}
  let j=R.findIndex(T=>T.every(v=>!badx.has(v))&&T.some(v=>!bady.has(v)));
  if(j<0)throw Error("phase two");
  let b=R[j].findIndex(v=>!bady.has(v));
  update(E,-1);update(R[j],-1);swap(i,a,j,b);update(E,1);update(R[j],1);switches++;
 }
 const degree=Array(m).fill(0);
 if(R.length!==Math.ceil(m*k/w))throw Error("rows");
 for(const T of R){if(new Set(T).size!==T.length)throw Error("duplicates");for(const x of T)degree[x]++}
 if(degree.some(x=>x!==k)||A.some(M=>[...M.values()].some(x=>x!==1)))throw Error("incidence");
 return [R,merges,switches];
}
function replay(){
 let cases=0,swaps=0;
 for(let w=2;w<=7;w++)for(let k=1;k<=5;k++)for(let r=1;r<=w;r++){
  const [R,d,s]=build((2*w-1)*(1+k*(w-1))+r,w,k);cases++;swaps+=s;
 }
 return {cases,swaps};
}
console.log(replay());
```
