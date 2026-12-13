# The 64-row tradeoff: legal sums versus actual A203069 steps

The 64-row optimum remains 224 repairs. This note resolves a different finite question: among the rank-three XOR kernels, how many arithmetically legal repairs can survive a specified level of agreement with the actual greedy path?

Use row labels 1 through 64. A three-dimensional subspace S of F₂⁶ repairs exactly the unordered pairs of distinct rows in each coset of S, where XOR acts on labels minus one. Thus there are 8·binom(8,2) = 224 repairs. Write C for the number of repaired pairs with odd composite sum, and A for the number that are consecutive in the **full** [A203069](https://oeis.org/A203069), both endpoints at most 64. Do not delete out-of-range terms before testing adjacency.

[Littlewood's exact endpoint census](https://github.com/eliottcassidy2000/math/blob/8596c6b3314f4483339e847cdcc84b52a293aef3/research/littlewood_a203069_perfect_seams_vs_actual_steps_20261213.md) established separate maxima A=39 and C=104. The joint nondominated pairs, with multiplicities of kernels at the pair, are:

| A | C | Kernels |
|---:|---:|---:|
|39|68|1|
|35|72|1|
|28|76|1|
|26|84|2|
|24|92|1|
|17|96|1|
|16|100|1|
|9|104|1|

For example, retaining at least 20 actual steps permits at most 92 legal sums; demanding at least 100 legal sums permits at most 16 actual steps. The four C=104 masks have A=2,2,6,9. The unique one attaining both C=104 and A=9 has nonzero XOR differences 13,16,29,34,47,50,63. Thus the step-optimal and legality-optimal ends cannot even be matched by the same choice among the legal maximizers.

## Exhaustion and independent replay

Every rank-three kernel has three independent nonzero generators; in characteristic two three distinct nonzero elements are dependent precisely if one is the XOR of the other two. Enumerate sorted triples, discard those dependent, and deduplicate their seven nonzero sums. The number of resulting kernels is (63·62·60)/(7·6·4)=1395, including the even-only kernels, whose two scores are zero. Simulate the least-unused greedy rule until all 64 labels have appeared, which happens at term 68. No later edge can have two in-range endpoints, since no label repeats. The prefix has 62 such edges. Loop over unordered pairs directly; use trial division, not a displacement bound or a prime table. The result was also checked by independent XOR-histogram enumeration of all 1240 parity-crossing kernels. This is a finite census of the secondary scores, not a change in the seam cost or a theorem about joint score asymptotics.

```js
console.log((()=>{
const q=64, comp=n=>{
  if (!(n&1) || n<9) return false;
  for(let d=3;d*d<=n;d+=2) if(n%d===0) return true;
  return false;
};
const seen=new Set([1]), actual=new Set();
let covered=1, x=1, stopping=1;
while(covered<q){
  let y=1;
  while(seen.has(y)||!comp(x+y)) ++y;
  if(x<=q&&y<=q) actual.add(q*Math.min(x-1,y-1)+Math.max(x-1,y-1));
  if(y<=q) ++covered;
  seen.add(y); x=y; ++stopping;
}
const kernels=new Map();
for(let a=1;a<q;++a) for(let b=a+1;b<q;++b)
for(let c=b+1;c<q;++c){
  if(c===(a^b)) continue;
  const S=[a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y);
  kernels.set(S.join(','),S);
}
const scores=[];
for(const S of kernels.values()){
  let A=0,C=0;
  for(let i=0;i<q;++i) for(const d of S){
    const j=i^d;
    if(i<j){ C+=Number(comp(i+j+2)); A+=Number(actual.has(q*i+j)); }
  }
  scores.push({A,C,S});
}
const frontier=scores.filter(x=>!scores.some(y=>y.A>=x.A&&y.C>=x.C&&(y.A>x.A||y.C>x.C))).sort((a,b)=>b.A-a.A);
const maxC=scores.filter(p=>p.C===104).map(p=>p.A).sort((a,b)=>a-b);
return {stopping,edges:actual.size,count:scores.length,frontier,maxC};
})());
```
