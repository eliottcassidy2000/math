# Preserve the same affine correction across several plateau intervals

[Gauss's inactive-frequency compression](https://github.com/eliottcassidy2000/math/blob/d4af3c3a29f874d371a9e7586a6d478ffe349ec9/research/gauss-gilbreath-shared-face-exact-inactive-frequency-prefix.md) gives one inactive bit for a prefix, two for an interval. A bank of q intervals, with *one common* affine correction, reduces to an exact binary code on at most 2q endpoint fragments. This works for weighted sums and for inspecting all interval counts jointly. It does not assume that minima on the different intervals occur for the same correction.

Let G use k named active bits, and write a candidate affine correction as an active character, its lowest nonzero inactive bit j (or none), higher inactive bits, and a constant. Fix the active character and j. In every interval, aligned blocks of size 2^(j+1) cancel by pairing across bit j. This leaves at most two endpoint fragments in each interval. First evaluate their signed base sums t_u using only the active character and j. These sums can be computed with the dyadic face procedure from Gauss's note. Drop any zero fragments.

Let b_u be the block base of fragment u restricted to the higher inactive bits. Choose one fragment as reference. The attainable relative sign vector is exactly the binary column space of the matrix with rows b_u XOR b_ref. One common overall sign is free via the affine constant. Thus if the matrix has rank ρ, inspect only 2^ρ relative patterns (both global signs for a joint count test). In particular **at most 1+ρ≤2q inactive bits** suffice: retain j and columns of any basis, folding the reference sign into the constant. Rank can be much smaller than the number of intervals, and allowing all relative signs independently is generally incorrect. If the constant is pinned, use the undifferenced matrix instead; a basis with at most 2q columns plus j suffices. For affine coefficient screens, restrict the allowed upper-bit vectors first and take the resulting affine image of the endpoint matrix; this preserves feasibility without claiming a sparse lift in the original coordinates.

For a weighted total, absorb interval weights in the fragment sums and maximize the absolute signed sum over the code. For simultaneous per-interval constraints keep the interval label of each fragment and add signs separately. Include the case with no inactive bit by direct dyadic evaluation. The method uses at most 2^k(m−k+1) active/low-bit settings and singly exponential time only in the rank of the endpoint register, apart from polynomial face computations.

## The four-corner XOR debt

For four distinct endpoint projections making an affine parallelogram, the product of the four signs must be +1. If their affine span has dimension two there are no further sign constraints, since the constant is free. Arbitrary signs would give weighted absolute bias Σ|t_u|. If the four nonzero base sums have negative product, the true best bias is smaller by **2 min |t_u|**: at least one correction sign cannot agree, and flipping the cheapest one attains the maximum. The same relation arises on the four vertices of the rooted XOR model; here it comes from the *named endpoint blocks*, so contracting to anonymous interval counts would not detect it. This connects to the shared-history renewal test, but does not assert that its different time-stage maps reduce to these same affine characters.

These are certified binary plateau calculations. They do not infer a binary reset or a prime adjacency theorem.

## Exact replay

2,500 small signed interval-bank fixtures against full frequency enumeration, including endpoint ranks through four.

```js
console.log((()=>{const parity=n=>{let p=0;while(n){p^=1;n&=n-1}return p};let seed=742;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>6)%n};
let checked=0,stats={};for(let rep=0;rep<2500;rep++){
const m=3+rand(5),N=1<<m,active=rand(N),inactive=(N-1)^active,g=Array.from({length:N},()=>rand(2)),q=1+rand(5),I=[];let pos=0;for(let k=0;k<q&&pos<N;k++){let a=pos+rand(4);if(a>=N)break;let b=Math.min(N,a+1+rand(9)),w=rand(7)-3;I.push([a,b,w]);pos=b+rand(3)}
const signed=(a,b,f)=>{let z=0;for(let i=a;i<b;i++)z+=1-2*(g[i&active]^parity(i&f));return z};
let bf=0;for(let f=0;f<N;f++)bf=Math.max(bf,Math.abs(I.reduce((z,[a,b,w])=>z+w*signed(a,b,f),0)));
let answer=0;
for(let af=active;;af=(af-1)&active){answer=Math.max(answer,Math.abs(I.reduce((z,[a,b,w])=>z+w*signed(a,b,af),0)));for(let j=1;j<N;j<<=1)if(j&inactive){
const B=2*j,F=[];for(let [a,b,w] of I){let u=Math.floor(a/B)*B,v=Math.floor((b-1)/B)*B;if(u===v){if(a>u||b<u+B)F.push([u,w*signed(a,b,af|j)]);}else{if(a>u)F.push([u,w*signed(a,u+B,af|j)]);if(b<v+B)F.push([v,w*signed(v,b,af|j)]);}}
const nz=F.filter(([,w])=>w!==0);if(!nz.length)continue;let [base]=nz[0],basis=[],all=[0],pivot={};
for(let h=2*j;h<N;h<<=1)if(h&inactive){let v=0;for(let i=1;i<nz.length;i++)if((nz[i][0]^base)&h)v|=1<<(i-1);
while(v){let k=31-Math.clz32(v);if(pivot[k])v^=pivot[k];else{pivot[k]=v;basis.push(v);all=all.concat(all.map(x=>x^v));break}}}
if(basis.length>nz.length-1)throw Error("rank");stats[basis.length]=(stats[basis.length]??0)+1;
for(let d of all){let z=nz[0][1];for(let i=1;i<nz.length;i++)z+=((d>>(i-1))&1)?-nz[i][1]:nz[i][1];answer=Math.max(answer,Math.abs(z));}
}
if(!af)break;}
if(answer!==bf)throw Error(JSON.stringify({m,active,I,bf,answer}));checked++;
}return {checked,stats};})());
```
