# Exact minimum depth of every adjacent-switch Gilbreath cube

This extends the [four-switch depth-ten matching calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/aeae2d634fa749463068d1fb8ec6d2839d47cb1b/abstract-concepts/gilbreath-four-switch-pascal-matching-wheel-span.md). Take a two-valued top gap word with k disjoint independently switched adjacent pairs, and require every switch to toggle the bottom apex between zero and the gap contrast. **Five and six switches both first fit at depth 13**. At that depth, their exact minimum individually admissible spans are **1308 and 1368**, respectively, and each minimum already admits one common wheel phase. No actual consecutive-prime occurrence is claimed for these new templates.

## Structural theorem at every depth

In F2 the shift polynomial of the absolute difference operator on normalized bits is (1+X); the bottom stencil at depth d is ((1+X)^d). Its nonzero coefficients are precisely the positions whose binary digits are a subset of d, by repeated squaring. An adjacent swap toggles the apex precisely when its edge crosses between a zero and a nonzero coefficient. Thus the exact switch capacity is the matching number of the path consisting of those edges.

Write w(m) for binary digit weight and t(m) for its trailing run of ones (zero for m=0).

- **Even d=2m.** The active sites are even, and there are (2^{w(m)}) of them. If every even site is active, there are only m odd partners and one active site must remain unmatched; every other can be matched. This is exactly m of the form (2^q-1). Otherwise split at a missing even site: match every active vertex to its right on the left of the split and to its left on the right of the split. The exact capacity is (2^{w(m)}-1[m=2^q-1]).
- **Odd d=2m+1.** The stencil is obtained by duplicating each entry of row m. The possible edges lie only between doubled blocks, so no two share a vertex. The submask positions at row m form (2^{w(m)-t(m)}) runs: the low t(m) bits fill each run and the next bit is zero. Both endpoints are active, hence there are exactly (2(2^{w(m)-t(m)}-1)) boundary edges.

Consequently for k≥2 and (p=\lceil\log_2 k\rceil), the exact minimum depth is

```
3·2^p−2       if k=2^p,
2^(p+1)−2     if k=2^p−1,
2^(p+1)−3     otherwise.
```

For k=1 the depth is 2. In the even case the smallest m with weight p is (2^p-1); if exactly (2^p) switches are required, move its highest one up one place to get the next smallest m. On the odd side, to get q=w(m)−t(m) high ones, the smallest possible m puts t=0 and those q ones at positions 1 through q. Thus the first odd possibility is (2^{\lceil\log_2(k+2)\rceil+1}-3), and comparing with the even minimum gives the display. Checked against the greedy path matching for all d<4096. The first fifteen depths are 2,4,6,10,13,13,14,22,29,29,29,29,29,29,30.

## Exact wheel search at depth 13

The only six legal edges have left endpoints 1,3,5,7,9,11 (indexed from zero). For each set of k edges, choose the two positive even gap values A<B and all fixed gaps in their complement. The total span is independent of the switch word. For a given span cap, (A≤\text{cap}/14) and (k(A+B)+(14-2k)A≤\text{cap}), so the search is exhaustive. A word has fifteen prime offsets. The union over switch words has (15+k≤21) offsets, so primes through 19 suffice both for the individual admissibility and the shared-phase tests. The phase test asks whether the offsets fail to cover at least one residue class at each such prime.

| k | min span | A,B | left endpoints | fixed gaps in order | common phases mod 9699690 |
|---:|---:|---|---|---|---:|
| 5 | 1308 | 24,186 | 1,3,5,7,9 | 24,186,24,24 | 576 |
| 5 | 1308 | 24,186 | 3,5,7,9,11 | 24,24,186,24 | 576 |
| 6 | 1368 | 54,156 | 1,3,5,7,9,11 | 54,54 | 1536 |

These are all minimizers. For five switches the unsigned contrast is 162; for six it is 102. In each chart the two parity banks agree on every k−1 named-gap marginal, since each gap reads at most one switch, yet their apices differ. The largest candidate site set has 21 points, not 64 words' worth of separate CRT constraints. The [undilated Dickson transfer](https://github.com/eliottcassidy2000/math/blob/ae611ec8cabd3b4cb504d83174c8e4f00fe2e143/research/hadamard-gilbreath-undilated-switch-bank-dickson.md) conditionally realizes the individually admissible words with their exact gaps. Unconditional wheel admissibility is not unconditional prime occurrence.

```js
const search=(k,max)=>{
 const edges=[1,3,5,7,9,11],P=[2,3,5,7,11,13,17,19];
 const configs=Array.from({length:64},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===k)
 .map(i=>edges.filter((v,j)=>i>>j&1));
 const wheel=V=>P.every(p=>new Set(V.map(x=>x%p)).size<p);
 let indiv=Infinity,common=Infinity,b1=[],b2=[],tests=0;
 for(let A=2;A<=max/14;A+=2)for(let B=A+2;k*(A+B)+(14-2*k)*A<=max;B+=2){
 for(const L of configs){
 const S=new Set(L),F=Array.from({length:14},(_,i)=>i).filter(i=>!S.has(i)&&!S.has(i-1));
 for(let z=0;z<2**F.length;z++){
 const f=F.map((_,j)=>z>>j&1?B:A);const span=k*(A+B)+f.reduce((a,b)=>a+b,0);
 if(span>max||(span>common&&span>indiv))continue;
 let x=0,j=0;const roots=[0],mid=[];
 for(let i=0;i<14;i++)if(S.has(i)){mid.push([x+A,x+B]);x+=A+B;roots.push(x);i++}else{x+=f[j++];roots.push(x);}
 tests++;
 const d={A,B,L,f,span};
 if(wheel([...roots,...mid.flat()])){
 if(span<common){b2=[];common=span}if(span===common)b2.push(d);
 if(span<indiv){b1=[];indiv=span}if(span===indiv)b1.push(d);
 } else if(span<=indiv && Array.from({length:2**k},(_,w)=>w).every(w=>wheel([...roots,...mid.map((v,j)=>v[w>>j&1])]))){
 if(span<indiv){b1=[];indiv=span}b1.push(d);
 }
 }}}
 return {k,tests,indiv,common,b1,b2};
};
for(const [k,s,n] of [[5,1308,2],[6,1368,1]]){
 const r=search(k,s);
 if(r.indiv!==s||r.common!==s||r.b1.length!==n||r.b2.length!==n)throw Error(k);
}
```

The [four-comb toothpick recursion](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md) is a guide to retaining seam adjacency rather than total area; here doubled Pascal blocks make the seam edges automatically disjoint. The [actual three-switch shallow-cell readout](https://github.com/eliottcassidy2000/math/blob/9d4e3bd91540ff8e1207be0fc6e74bbf89be052a/research/weil-gilbreath-actual-prime-cube-shallow-apex-fault-budgets.md) keeps the named Walsh masks instead of replacing them by switch cardinality. The two notions of certificate are separate: a matching certifies independent switch toggles, a wheel certifies no local congruence obstruction, and a direct sieve would be needed to realize these larger cubes on actual primes. None of the results addresses the prime-2 leading wall.
