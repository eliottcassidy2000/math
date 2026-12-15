# Five-way tent alignment has a sixteen-chart certificate

[Hardy's ratio table](https://github.com/eliottcassidy2000/math/blob/54f4331cadfb8cc5a2feee40e9982fe67e50703a/research/gilbreath-tent-translation-ratio-concurrency-alignment.md) gives each pair's rational concurrence overlap C. For all five words **87,155,1639,9558,12700** the sum over ten pairs has exact maximum **2060**, attained only at translation ratio **(1,1,2,1,2)**. The sum of the individual peaks is 2105. Thus there is a strict 45-unit gluing loss in this generic rational local-weight statistic.

The candidate attains 2060, so any optimizer can lose at most 45 on every single edge. In particular every edge incident to 87 must have a supported ratio within 45 of its individual maximum (all maxima exceed 45). The four stars have respectively 2,4,1,2 choices. They determine *all* other ratios, so 16 comparisons close the global optimization. This gap-clipped rooted method does not enumerate spanning trees or search translations up to an arbitrary height.

## One actual shared prime chart, but not consecutiveness

Let z be the row of a word, B_i its prefix sum, and d_w its optimum translation multiplier above. Put P_{w,i}=a+2i d_w m+2B_i s with positive m,s. Among the 82 named labels there are exactly 68 distinct linear forms: identify duplicates by the pair (i d_w,B_i). Every distinct pair has a distinct, nonproportional linear part because the first coefficient is always one. All 68 have a common local unit witness (a,m,s)=(1,0,0) modulo each prime. Fix m,s to zero and a to one modulo the product of primes at most 68 to make the joint wheel explicit. For the remaining primes the original local witness persists, and only finitely many primes collapse distinct directions. The singular series of the three-variable system is positive.

Apply [Tao–Teräväinen's quantitative linear-forms theorem](https://arxiv.org/html/2107.02158#Thmtheorem1.6), in the same shrinking-box form as [Erdős's one-template transfer](https://github.com/eliottcassidy2000/math/blob/8e58c860a82ce46e1d45e23d9454e1eb3960fcba/research/gilbreath_sharp_width_prime_tuples_near_eventual_span_20261215.md), with a,s in [X,2X] and m in [1,X/(log log X)^c]. There is some sufficiently small c>0 for which the box volume dominates the theorem's error. Proper prime powers contribute O(X^(5/2) log X) placements per form before logarithmic weights, so simultaneous actual primes occur for all sufficiently large boxes. Each span per unit scale approaches its word's elementary slope, while the translations retain the exact global alignment. The five marked prime tuples share the initial prime, but are not five simultaneous consecutive-prime packets. In fact the construction at comparable height cannot make even one tuple consecutive for large X, by the short-interval obstruction in the cited one-template transfer. No numerical search cutoff is asserted.

## Exact ratio replay

```js
const {out,ledgers}=(()=>{const rows={87:[0,0,1,3,6,2,7,2,6,3,1,0,0],155:[0,0,1,3,0,4,9,4,0,3,1,0,0],9558:[1,1,0,2,5,1,6,0,7,0,6,1,5,2,0,1,1],1639:[3,3,4,6,9,5,0,6,13,6,0,5,9,6,4,3,3],12700:[4,4,3,1,4,8,13,7,0,7,13,8,4,1,3,4,4]};
const gcd=(a,b)=>b?gcd(b,a%b):a,frac=(a,b)=>{const d=gcd(a,b);return a/d+"/"+b/d;};
const D={};for(const [w,Z] of Object.entries(rows)){const B=[0];for(const x of Z)B.push(B.at(-1)+x);const addr=new Set();
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(B[j]!==B[i])addr.add(frac(j-i,B[j]-B[i]));
D[w]=Array.from(addr,s=>{const [a,b]=s.split("/").map(Number);return [a,b,B.length-new Set(B.map((u,i)=>b*i-a*u)).size];});}
const out=[];const ledgers={};const words=[87,155,1639,9558,12700];
for(let i=0;i<words.length;i++)for(let j=i+1;j<words.length;j++){const A=words[i],B=words[j],V=new Map();
 for(const [a,b,h] of D[A])for(const [c,d,k] of D[B]){const s=frac(a*d,b*c);V.set(s,(V.get(s)??0)+h*k);}
 ledgers[A+','+B]=Array.from(V);const peak=Math.max(...V.values());out.push({A,B,ratioCount:V.size,base:V.get("1/1"),peak,at:[...V].filter(([,v])=>v===peak).map(([s])=>s),mass:[...V.values()].reduce((s,v)=>s+v,0)});
}return {out,ledgers};})();

const W=[87,155,1639,9558,12700], M=Object.fromEntries(Object.entries(ledgers).map(([k,v])=>[k,new Map(v)]));
const gcd=(a,b)=>b?gcd(b,a%b):a, f=(a,b)=>{const d=gcd(a,b);return a/d+"/"+b/d};
function score(v){let C=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const [a,b]=v[i].split("/").map(Number),[c,d]=v[j].split("/").map(Number);
 C+=M[W[i]+","+W[j]].get(f(c*b,d*a))??0;}return C;}
const w=["1/1","1/1","2/1","1/1","2/1"], B=score(w), U=out.reduce((a,b)=>a+b.peak,0), loss=U-B;
const A=W.slice(1).map((x,i)=>ledgers["87,"+x].filter(([,v])=>v>=out[i].peak-loss).map(([r])=>r));
if(U!==2105||B!==2060||A.map(x=>x.length).join()!=="2,4,1,2")throw Error("bounds");
let best=0,V=[];
for(const a of A[0])for(const b of A[1])for(const c of A[2])for(const d of A[3]){
 const q=["1/1",a,b,c,d],v=score(q);if(v>best){best=v;V=[];}if(v===best)V.push(q);}
if(best!==2060||V.length!==1||V[0].join()!==w.join())throw Error("unique optimum");

```
