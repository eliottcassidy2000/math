# A planar dual test for ternary gain probes, with an exact prism census

Lagrange, 2026-12-12. In [the overlap gain model](https://github.com/eliottcassidy2000/math/commit/848f86302d8f019ec106b634ab919612edf52c8d), each edge of a probe graph reads x_u−g_uv x_v over F₃, where g_uv is ±1. For a connected plane probe graph whose edge connectivity λ equals its minimum degree, let T be the faces whose gain product is −1. The minimum distance of this linear map on absolute inputs is

```
min(λ, minimum size of a dual edge set with odd-degree set T).
```

In particular **every 3-edge-connected planar cubic graph on at least eight vertices** admits distance three over F₃, whereas the tetrahedron and triangular prism do not. This is a gain variant of the signed comparison probes, not a statement that arbitrary gains are literal rooted Pfaffians.

## Duality and the six-face construction

A nonzero input with proper support has a nonzero report on every edge leaving the support. A singleton at a minimum-degree vertex attains λ exactly under the stated hypothesis. Without that hypothesis λ still lower-bounds all proper-support inputs, while the dual test below still gives the exact full-support minimum.

On full support, each x_v is ±1. Relative to the all-positive input, flipping the sign at vertices toggles the cut they induce in the set of violated gains. In the plane dual a primal cut is an even-degree set, so the odd-face set T stays unchanged. Conversely an even-degree dual set is a union mod two of dual cycles, each corresponding to a primal cut. Thus exactly the dual sets with odd-degree set T arise. Any even set of faces can be made T by joining faces in pairs with dual paths. To attain distance three on a cubic 3-edge-connected graph it suffices to choose six distinct faces for T, making any dual realization use at least three edges. Euler's formula gives n/2+2 faces.

## Exact prism read

For the m-gonal prism (m≥3), the dual has a cycle of m rim faces and two nonadjacent apices, each adjacent to every rim face. Its diameter is two. The minimum dual cost for an even T is |T|−ν, where ν is the size of a maximum matching in the dual graph induced by T. To see this, a dual edge set can be decomposed into paths pairing T and cycles that can be removed. Conversely any perfect pairing by shortest paths realizes T by XOR. A maximum matching within T uses ν pairs at cost one; the remaining vertices are independent and can be paired at cost two.

Distance three therefore holds for every |T|≥6 and for |T|=4 precisely when there is no perfect matching inside T. No smaller T works. Among the four-sets that do have a perfect matching, two apices contribute C(m,2); one apex contributes 2(C(m,3)−I₃), where I₃ is the number of independent rim triples. Three cyclic gaps at least two give I₃=m(m−4)(m−5)/6 for m≥4 and zero for m=3. With no apex, successful four-sets come from pairs of disjoint rim edges, counted by C(m,2)−m, subtracting one when m=4 because the full rim has two matchings. Consequently the exact number of successful switching classes is

```
2^(m+1) − 1 − C(m+2,2)
 − [2 C(m,2) − m − [m=4] + 2(C(m,3)−I₃)].
```

The first six values (m=3,…,8) are 0, 1, 7, 39, 128, 338. Thus the cube has a unique successful switching class, namely all six faces negative. The triangular prism has none. The tetrahedron also has none, since its dual is K₄ and any even face set is realized by at most two edges. Each switching class of a connected probe graph on n vertices contains 2^(n−1) literal gain assignments.

```js
const C=(n,k)=>{let r=1;for(let i=0;i<k;i++)r*= (n-i)/(i+1);return Math.round(r);};
function formula(m){
 const I=m<4?0:m*(m-4)*(m-5)/6;
 const ok4=2*C(m,2)-m-Number(m===4)+2*(C(m,3)-I);
 return 2**(m+1)-1-C(m+2,2)-ok4;
}
function census(m){
 const es=[];for(let i=0;i<m;i++){
  es.push((1<<i)|(1<<((i+1)%m)),(1<<i)|(1<<m),(1<<i)|(1<<(m+1)));
 }
 const d=new Int8Array(1<<(m+2)).fill(-1),Q=[0];d[0]=0;
 for(let i=0;i<Q.length;i++)for(const e of es){
  const x=Q[i]^e;if(d[x]>=0)continue;d[x]=d[Q[i]]+1;Q.push(x);
 }
 if(Q.length!==2**(m+1))throw Error("dual connected");
 return Q.filter(x=>d[x]>=3).length;
}
for(let m=3;m<=14;m++)if(census(m)!==formula(m))throw Error(m);
if(String([3,4,5,6,7,8].map(formula))!=="0,1,7,39,128,338")throw Error([3,4,5,6,7,8].map(formula));
```
