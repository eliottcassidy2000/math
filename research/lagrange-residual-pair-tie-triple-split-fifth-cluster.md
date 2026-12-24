# A tied residual pair read with a split residual triple read

Take the circulant on Z/15 with positive steps S={1,2,4,5,6,7,12}. Compare deletion of {0,1} with deletion of {0,5}. This answers the residual-host follow-up to [the 27-vertex fourth-order construction](https://github.com/eliottcassidy2000/each-problem/commit/61a4803ef3c3f5077da7d6bdd2bdfa88039777f3). The residual hosts each have 87 directed triangles and identical full ordered pair intersection bins (3170,3630,682,87). Yet their ordered disjoint triple lift difference is

    90t^5 + 156t^6 + 42t^7

(second minus first) for every positive integer fiber size t. At t=3 their unordered disjoint external-pair counts both equal 2,157,435, while unordered external-triple counts are 1,010,370,726 and 1,010,408,634. The residual triple difference is 37,908 whole packs. The exact replay excludes a split under the full pair-bin tie in odd cyclic hosts of orders 7,9,11,13; smaller hosts cannot have a residual separation (only up to three sites at orders 3 and 5).

## Consequence for the assembled tournaments

Use the comparison on two 45-vertex tournaments obtained by replacing every site by a triple, transitive except for the two marked cyclic modules. They share the full induced six-deck by the [two-module argument](https://github.com/eliottcassidy2000/each-problem/commit/61a4803ef3c3f5077da7d6bdd2bdfa88039777f3): zero or one full changed module gives invariant contributions by translation; with both full changed modules the formal product of the two same factors is independent of their cross orientation.

The disjoint triangle packing numbers agree through four triangles. Indeed terms with zero/one fully internal triangle agree by translation, and terms containing both internal triangles use a residual external packing of size at most two. At packing size five the difference comes from exactly those two internal triangles and three external ones, hence 37,908. In the triangle-only signed gas P(z)=Σ_j (-1)^j d_j z^j, the difference of [z^5](-log P) is +Δd₅ because lower coefficients agree. Therefore the *five-triangle* contribution to the degree-fifteen trace changes by **568,620**. This does not assert that other packet shapes in the fifteenth trace are fixed.

## Exact polynomial

Take ordered residual triangles A,B,C. Let u be the number of base sites occurring in exactly two and v the number in all three. The number of disjoint external lifts of the ordered triple is

    t^(9−u−2v) (t−1)^(u+v) (t−2)^v.

One factor t(t−1) arises at each doubly used site and t(t−1)(t−2) at each triply used site. Apply the formula to every ordered triple, including repeats of a base triangle (with possible distinct physical lifts). A binomial expansion gives the stated difference. The same formula for two external triangles depends only on their pair intersection size, so the equal pair bins give equality at all t. The positive polynomial makes the next-order separation structural rather than a size-three numerical accident.

Read across [cubic independence data](https://github.com/eliottcassidy2000/math/commit/0e1a7f0a2174ec484af7347569ae56611be677b8), [complementary six-site pairs](https://github.com/eliottcassidy2000/math/commit/1aaf0ab0a55a14fabcb46559d5a3176287a4e2d2), and [the all-conflict table](https://github.com/eliottcassidy2000/math/commit/44c6e64cc7229ec5942862ac768bd5957e70c43a). The method is distinct from [the 21-site Paley substitution](https://github.com/eliottcassidy2000/math/commit/78df072cac6edbb481920488bc51995750cb3c48), which changes a connected packet via three cyclic modules and keeps the entire eight-deck.

```javascript
// Exhaustive affine-orbit scan, residues up to 23. It stops at the first witness.
console.log((()=>{
let rows=[]; const gcd=(a,b)=>b?gcd(b,a%b):a, pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
for(let n=7;n<=23;n+=2){let m=(n-1)/2,unit=Array.from({length:n-2},(_,i)=>i+2).filter(u=>gcd(u,n)===1), reps=0,ties=0;
for(let mask=0;mask<1<<m;mask++){
const S=Array.from({length:m},(_,i)=>mask>>i&1?n-1-i:i+1);let skip=false;
for(let u of unit){let rm=0;for(let d of S){let x=u*d%n;if(x>m)rm|=1<<(n-x-1);}if(rm<mask){skip=true;break;}}
if(skip)continue;reps++;const A=new Set(S),T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A.has(j-i)===A.has(k-j)&&A.has(j-i)===A.has(n+i-k))T.push(1<<i|1<<j|1<<k);
let map=new Map(); const tris=(L,t)=>{let z=0;for(let a of L)for(let b of L)for(let c of L){let r=pc(a&b&c),d=pc(a&b)+pc(a&c)+pc(b&c)-2*r;z+=t**(9-d-r)*(t-1)**d*(t-2)**r;}return z/6;};
for(let j=1;j<=m;j++){let L=T.filter(x=>!(x&(1|1<<j))), bins=[0,0,0,0];for(let a of L)for(let b of L)bins[pc(a&b)]++;
let key=bins.join();const old=map.get(key);if(old){ties++;const a=tris(old.L,3),b=tris(L,3);if(a!==b)return {n,S,mask,bins,positions:[old.j,j],triple:[a,b],rows};}
else map.set(key,{L,j});
}}
rows.push({n,reps,ties});}
return {rows};})());
```
