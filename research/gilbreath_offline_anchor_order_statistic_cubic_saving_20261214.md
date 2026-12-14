# Opposite sorting beats the three-quarter cubic-scale threshold

In the [universal offline proper-GCD model](https://github.com/eliottcassidy2000/math/blob/26cc10faa9627b7c43eb9b92ad57c9c4b3d824c4/research/gilbreath_offline_anchor_bank_small_centers_three_quarters_cubic_saving_20261214.md), one can withhold a fraction **379/500 = 0.758** of the eligible primes up to the cubic scale, improving the previous 3/4 threshold. With m eligible primes up to the square-root scale and h up to the cubic scale, this gives a saving at least (379/750 − o(1))h relative to ceil(2m/3). This is a construction, not an upper bound on possible savings. A separate explicit finite witness at X=100,000,000 with 2 removed uses **775** anchors instead of 776.

## Construction and product order statistics

Set T=X^(1/3), α=379/500 and s the greatest multiple of 4000 not exceeding αh. Of the first 4s primes, take the first s as centers, the next s as withheld, and the remaining 2s as leaves. Split each of the first two groups into M=2000 blocks of equal size. Assign center block i to withheld block j determined by the permutation below; the withheld block count is in reverse order. Pair consecutive centers inside a block and pair their consecutive withheld primes. For each paired pair (c,d) and (v,w), form four provisional factors (cv,dv,cw,dw). A leaf will be attached to each such row. The two center words are the two rows using their center; the two withheld words each cross those two centers; each leaf has a unique singleton. Across independent pairs all supports are disjoint, and within a pair they are distinct.

Sort the provisional products in increasing order, and assign the leaves in decreasing order. This is optimal for the bottleneck with the provisional rows fixed: if larger factors are paired together, swapping the two leaves cannot raise the maximum. The reason to change the block permutation is therefore not to optimize one hand-matched triple but to shape the **sorted** distribution of provisional products.

By the prime number theorem uniformly at ranks O(h), the center in block i is at most αT(i+1)/M+o(T), and the corresponding withheld value is at most αT(2−j/M)+o(T). Both partners of every within-block pair respect those upper endpoints. Block i supplies equally many rows, each with scaled provisional product bounded by α²(i+1)(2M−j)/M²+o(1). Sorting preserves coordinatewise domination by the sorted list of these repeated block upper bounds. In the r-th such block of the sorted list (zero-indexed), the largest remaining scaled leaf is at most α(4−2r/M)+o(1). The maximum cubic product, divided by X, is at most

`α³ × 18,349,437,600 / 8,000,000,000 + o(1) < 1`.

The integer maximum is checked below. All remaining primes use the untreated two-rows-for-three gadget (and singleton rows for up to two residual primes), where the rows contain at most two factors no greater than sqrt(X). This gives 2s+ceil(2(m−4s)/3)=ceil(2(m−s)/3) rows.

The incidence condition certifies a proper divisor: a squarefree row containing p handles powers of p, and two small different primes have differing nonzero support, so one row contains just one of them. If a target has only one eligible small prime and a factor larger than sqrt(X), no row contains that large factor. None of this determines whether a live fold-selected address is composite.

## Integer certificates

~~~js
const pi=[26,49,15,44,36,12,11,5,37,16,2,4,3,1,41,23,20,9,40,19,22,46,24,28,33,30,8,0,10,13,25,32,6,35,7,14,34,18,29,21,27,39,31,17,42,43,38,45,48,56,51,47,55,52,59,50,58,65,53,63,66,57,64,76,70,62,74,71,60,82,72,80,77,94,73,54,61,84,68,78,67,75,79,89,91,69,99,86,81,96,93,92,98,90,85,97,87,83,88,95];
const L=2000,K=20;
if(new Set(pi).size!==100||pi.some(x=>x<0||x>=100))throw Error("permutation");
const B=Array.from({length:L},(_,i)=>{
 const j=K*pi[Math.floor(i/K)]+i%K;
 return (i+1)*(2*L-j);
}).sort((x,y)=>x-y);
const num=Math.max(...B.map((b,i)=>b*(4*L-2*i)));
if(num!==18349437600||BigInt(num)*379n**3n>=BigInt(L)**3n*500n**3n)
 throw Error("cubic bound");

function primes(X){const p=[];for(let x=3;x*x<=X;x+=2){let ok=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){ok=false;break;}if(ok)p.push(x);}return p;}
function rows(p,s,V){const A=[]; for(let i=0;i<s;i+=2){let x=p[s+V[i]],y=p[s+V[i+1]];A.push([p[i],x],[p[i+1],x],[p[i],y],[p[i+1],y]);}
 A.sort((a,b)=>a[0]*a[1]-b[0]*b[1]);A.forEach((r,i)=>r.push(p[4*s-1-i]));
 return A;
}

const X=1e8,s=66,p=primes(X),V=[51,48,60,35,64,65,38,55,26,40,47,49,62,24,59,54,46,36,42,44,41,53,45,43,63,61,56,58,50,57,37,52,32,25,31,34,27,33,15,29,16,30,39,28,19,22,2,11,17,8,5,14,13,23,6,20,18,7,21,10,12,0,3,9,4,1];
if(new Set(V).size!==s||V.some(x=>x<0||x>=s))throw Error("finite permutation");
const R=rows(p,s,V);
for(let j=4*s;j<p.length;){
 if(j+2<p.length){R.push([p[j],p[j+1]],[p[j+1],p[j+2]]);j+=3;}
 else R.push([p[j++]]);
}
const support=new Map(p.map(q=>[q,[]]));
R.forEach((r,i)=>{
 if(r.reduce((a,b)=>a*b,1)>X||new Set(r).size!==r.length)throw Error("row cap");
 for(const q of r)support.get(q).push(i);
});
if(R.length!==775||new Set([...support.values()].map(a=>a.join())).size!==p.length||
  [...support.values()].some(a=>a.length===0))throw Error("finite code");
console.log({num,anchors:R.length});
~~~
