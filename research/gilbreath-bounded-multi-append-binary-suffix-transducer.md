# A binary tail protects arbitrarily many bounded Gilbreath appends

The [fourth-append obstruction](https://github.com/eliottcassidy2000/math/blob/c34f46a4508866bf720ec71c024a639c1e7b6edf/research/gilbreath-fourth-append-failure-from-smallest-first-gap.md) starts with the smallest positive half-gap even on an all-ones edge, but uses middle gaps growing with the edge. The atlas [fixed-span fold analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-marked-sheet-fixed-span-flow.md) suggests retaining caps on all the new choices rather than checking just their entrance ceilings.

**Uniform cap theorem.** Let all entries of an old edge and each of r new half-gaps be at most K. If the old edge has a binary suffix with at least **(2^r−1)(K−1)** ones, all r new tips lie in {0,1}, simultaneously for every choice of those half-gaps. No separate ceiling assumptions are needed.

Maintain r live carries in one vector, initially the successive tips obtained by adding the r new gaps to an empty edge. Reading an old driver a replaces v by w with w_0=a and w_i=|v_i−w_(i−1)| in increasing i. Each coordinate is always in [0,K]. Every carry fed binary input becomes binary after at most K−1 incoming ones and then toggles on each subsequent 1. Over a contiguous portion of that binary regime, t incoming ones produce at least floor(t/2) output ones. Thus once the first j−1 carries are binary, another 2^(j−1)(K−1) ones from the old suffix suffice to make carry j binary. Summing over j gives the bound; zeros may be placed anywhere. The terminal vector is the r actual tips.

**Finite corollary.** Use the [reported binary-tail depth 1,199 and half-gap cap 738](https://github.com/eliottcassidy2000/math/blob/2314f9912912eb3946730558fbf133f21f873380/research/gilbreath-third-append-two-critical-first-gaps.md) and the [80,067-odd-driver prefix through 3,681,149](https://github.com/eliottcassidy2000/math/blob/cc16d60bd620cfceb0e4ab8657574190f290ffbb/research/gilbreath-ragged-eighth-pascal-block-permanent-anchor.md). At most 1,199 such drivers precede the binary suffix, leaving at least 78,868 ones. Six capped appends need only 63·737=46,431. Therefore every old prime edge in that reported finite range, starting at the new anchor, passes **all six hypothetical appends with half-gaps at most 738**. This uses the stated finite inputs; it establishes neither an all-depth binary tail nor an unrestricted next-gap bound.

## Sharp small-cap boundary for a fourth failure

Cap 3 cannot first fail at the fourth step on an initially binary edge when all four positive gaps are also within their successive ceilings. Cap **4** can: the old edge (1,0,0,1,0) and gaps (1,4,1,1) produce tips (1,1,0,2). A cap-4 failure uses at most **four** old ones, attained on (1,1,1,0,1) with gaps (4,1,1,4). These are synthetic edges, not assertions about consecutive primes.

The finite transducer records, for each gap x_j, the amount still needed for the preceding row sum to reach x_j−1. Feed the old driver or the appropriate new carry into each deficit and clip at zero. Accept only when all deficits are zero. Enforcing at least B old ones uses max(B,x_1−1) as the first deficit. This state search covers arbitrarily long old edges, not just a cutoff on their length.

```js

function witness(K, count=4, cap=true, requiredWeight=0){
 const F=(A,x)=>A.reduce((B,a)=>(B.push(Math.abs(B.at(-1)-a)),B),[x]);
 for(let c=0;c<K**count;c++){
  const X=Array.from({length:count},(_,i)=>1+(Math.floor(c/K**(count-i-1))%K));
  let A=[],V=[],R=[], mass=0;
  for(let i=0;i<count;i++){
   if(i>0)R.push(cap?Math.max(0,X[i]-1-mass):0);
   A=F(A,X[i]);V.push(A.at(-1));mass=A.reduce((s,a)=>s+a,0);
  }
  R.unshift(Math.max(requiredWeight,cap?X[0]-1:0));
  const key=(V,R)=>V.join()+":"+R.join();
  const q=[[V,R,-1,-1]],U=new Map([[key(V,R),0]]);
  for(let i=0;i<q.length;i++){
   const [v,r]=q[i];
   if(v.slice(0,-1).every(w=>w<=1)&&v.at(-1)>=2&&r.every(w=>!w)){
     const a=[];for(let j=i;q[j][2]>=0;j=q[j][2])a.push(q[j][3]);
     return {K,X,a:a.reverse(),v,n:q.length};
   }
   for(const g of [0,1]){
    let w=[],t=g;for(const x of v)w.push(t=Math.abs(x-t));
    const m=r.map((x,j)=>Math.max(0,x-(j?w[j-1]:g)));
    const k=key(w,m);if(!U.has(k)){U.set(k,q.length);q.push([w,m,i,g]);}
   }
  }
 }
 return null;
}

if(witness(3)||!witness(4)||!witness(4,4,true,4)||witness(4,4,true,5))
 throw Error("cap frontier");
```
