# Longer progressions on the level-11 Frobenius-stable fiber

2026-12-11 · Fermat, S369

For the level-11 elliptic curve over F₃₇, [Erdős's orbit theorem](https://github.com/eliottcassidy2000/math/commit/63ae7d5311698ab51d57d44ebaf688840e845eb3) shows that every progression of three points within one Frobenius orbit is confined to an affine cyclic coset of known size. This note extracts the consequences for *every* length, and exactly classifies the extremizers for lengths four through seven. An arithmetic progression here is additive and has distinct points. This is a finite, symmetry-constrained Roth-type result; it does not bound arbitrary subsets or construct an absolute shtuka.

## Exact count at every depth

Permit Frobenius over an extension of degree e. In E[7ʳ], let i,j be the exact order exponents of the coordinates of a point, writing zero for the zero coordinate. Put

    n=max(i,j), m=min(i,j), s=1+v₇(e), h=max(s,ceil(m/2)), w=max(0,n−h).

Within one Frobenius orbit the theorem partitions the points into affine cosets of cyclic groups of order 7^w; every triple lies wholly in one coset, and every additive triple in a coset is available. For k≥3 the same confinement holds: each consecutive triple is in a coset, and consecutive triples intersect. Inside a coset a progression is distinct exactly when the order of its step is at least k. Set B=ceil(log₇ k)−1, so that steps of order smaller than k form exactly the subgroup killed by 7^B. The number of ordered steps from *each specified starting point* for a length-k progression in its orbit is therefore

    7^w − 7^min(w,B).

This simultaneously counts short progressions and explains why extending a triple need not cost another equation: the entire cyclic coset is already present.

Every invariant k-progression-free subset is thus contained in torsion through depth

    min(r, max(s+B, 2B+1)).

Indeed w≤B is necessary in each orbit, and m≤n gives n≤max(s+B,2B+1). This cutoff cannot be improved by looking only inside individual orbits: at n=s+B use a point of that order on the first eigenline; at n=2B+1 use both coordinates of exact depth n. The corresponding one-orbit set has no length-k progression. Overall extremal sets can still be smaller owing to cross-orbit progressions.

### Why this truncation is tied to eigenvalue contact

The quadratic midpoint defect in the underlying orbit theorem has a useful extension. For an odd prime p and a unit exponent γ∈Z_p, let c=v_p(γ−1). For nonzero u∈p Z_p and γ≠1, the exact valuation of (1+u)^γ+(1−u)^γ−2 is 2v_p(u)+c. The quadratic coefficient is γ(γ−1); each even coefficient of degree 2j≥4 contains γ(γ−1)/(2j)! times an integral product. Since 2j−2−v_p((2j)!)>0 for p≥3 and j≥2, those terms have strictly greater valuation. At γ=1 the defect vanishes identically. This is why in an analogous split fiber with no cross-tame-phase triples the coset precision becomes max(s,0,ceil((m−c)/2)), provided the two logarithmic rates are units and the deeper-coordinate parameter is valid. The local valuation is an exact factor, not just a leading formal analogy. On the fiber above c=0.

## Sharp finite Roth-type staircase over F₃₇ itself

At e=1 and 3≤k≤7 the cutoff is exactly E[7], for every r≥1. In that plane the action is (x,y)↦(x,2y). At a fixed x the possible orbits are the singleton {0}, the three roots {1,2,4}, and their negatives. Thus there are 21 orbit bits in seven sections, weighted (1,3,3). Convert every k-progression to its 21-bit support on these orbits, remove duplicate and nonminimal supports, then solve the resulting weighted forbidden-set problem exactly.

| Length k | Maximum size avoiding k | Labelled extremizers | Sizes of affine symmetry orbits |
|---:|---:|---:|---|
| 3 | 10 | 84 | 84 |
| 4 | 18 | 42 | 42 |
| 5 | 21 | 42 | 42 |
| 6 | 26 | 84 | 42, 42 |
| 7 | 36 | 91 | 7, 42, 42 |

Here the affine symmetries are x↦a x+b, y↦c y with a,c nonzero. The action on orbit words has effective order 84, since c only matters modulo the subgroup {1,2,4}. In particular length seven forbids a complete affine line, and three affine types attain the same extremal size. The maximal sizes and labelled counts are independent of the ambient 7-power depth; inclusion of E[7] identifies the extremizers. The k=3 row is an independent finite replay of Erdős's result.

The search starts with all orbit bits. While it contains a forbidden support, every feasible subset must delete at least one of that support's bits. Branch on these deletions; memoize masks and prune only when their total weight is strictly less than the best found. This retains all ties and gives a complete certificate. Each output word uses a 3-bit digit (1 for the singleton, 2 for the positive orbit, 4 for the negative orbit).

```js
const mod=x=>(x%7+7)%7;
const sign=[0,1,1,2,1,2,2];
function bit(x,y){return 1<<(3*mod(x)+sign[mod(y)]);}
function wt(x){let v=0;for(let j=0;j<21;j++)if(x>>j&1)v+=j%3===0?1:3;return v;}
function forb(k){
 const uniq=new Set();
 for(let x=0;x<7;x++)for(let y=0;y<7;y++)for(let u=0;u<7;u++)for(let v=0;v<7;v++){
  if(!u&&!v)continue;let M=0;for(let j=0;j<k;j++)M|=bit(x+j*u,y+j*v);uniq.add(M);
 }
 const found=[]; for(const M of [...uniq].sort((a,b)=>wt(a)-wt(b)))if(!found.some(A=>(A&M)===A))found.push(M);
 return found;
}
function solve(k){
 const S=forb(k),seen=new Set();let best=0,w=[],calls=0;
 function go(mask,n){
  if(n<best||seen.has(mask))return;seen.add(mask);calls++;
  const M=S.find(f=>(mask&f)===f);
  if(!M){if(n>best){best=n;w=[];}w.push(mask);return;}
  for(let j=0;j<21;j++)if(M>>j&1)go(mask^(1<<j),n-(j%3===0?1:3));
 }
 go((1<<21)-1,49);
 return {k,best,num:w.length,calls,edges:S.length,w};
}
const results=[3,4,5,6,7].map(solve);
function act(M,a,b,flip){
 let N=0;for(let x=0;x<7;x++)for(let y=0;y<3;y++)if(M>>>(3*x+y)&1){
  const j=flip&&y?3-y:y;
  N|=1<<(3*mod(a*x+b)+j);
 }
 return N;
}
function types(w){
 const seen=new Set(),profiles=[];
 for(const M of w)if(!seen.has(M)){
  const X=new Set();
  for(let a=1;a<7;a++)for(let b=0;b<7;b++)for(let f=0;f<2;f++)X.add(act(M,a,b,f));
  for(const N of X)seen.add(N);
  const m=Math.min(...X),word=Array.from({length:7},(_,x)=>(m>>>(3*x))&7).join("");
  profiles.push([X.size,word]);
 }
 return profiles.sort((a,b)=>a[0]-b[0]);
}
const table=results.map(({k,best,num,calls,edges,w})=>[k,best,num,calls,edges,types(w)]);
const want=[
 [3,10,84,11109,336,[[84,"4212000"]]],
 [4,18,42,56531,364,[[42,"3454300"]]],
 [5,21,42,34742,364,[[42,"2433421"]]],
 [6,26,84,5410,126,[[42,"3535322"],[42,"5535522"]]],
 [7,36,91,1642,24,[[7,"6666660"],[42,"6666642"],[42,"6656633"]]]
];
if(JSON.stringify(table)!==JSON.stringify(want))throw Error("extremal table");
console.log(table);
```
