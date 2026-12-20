# Exact crossed-anchor repairs from sparse grids and rook products

Keep the crossed-anchor bank with d anchors per shore. Under [Weil's grounded criterion](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md), repairing to distance d is exactly making a graph of hidden signs and one ground vertex d-edge-connected. Let the hidden rectangle have r=k−d rows and s=m−d columns, both positive, N=rs, and Δ=r+s−2. Internal edges are simple rook moves. Up to d parallel ground incidences at any vertex are available using distinct anchor leaves, so both constructions below consist of distinct physical reports.

## Exact sparse regime, all d≥Δ+1

The minimum extra count is

    dN − NΔ/2.

The hidden degree sum requires at least dN incidences; each internal edge pays twice rather than once, and at most NΔ/2 internal edges exist. For equality keep all rook edges and attach every hidden vertex to ground with d−Δ edges. If a nonempty ground-free set has j vertices, its cut has size d j−2e(S), which is at least j(d−min(Δ,j−1)). For j≤d use j(d−j+1)≥d; for j≥d use Δ≤d−1. This proves every cut has size at least d, including the one separating all hidden vertices from ground.

## Exact degree bound when a regular product fits

Suppose there are simple d₁-regular, d₁-edge-connected and d₂-regular, d₂-edge-connected spanning graphs on the r row labels and s column labels, respectively. Assume d₁,d₂≥1, d₁+d₂=d, s d₁≥d, r d₂≥d. Then the exact extra count is

    ceil(d(N+1)/2).

Their Cartesian product sits in the rook grid and is d-regular. It is d-edge-connected: if every row of a cut is mixed, horizontal edges give at least r d₂; if every column is mixed, vertical edges give at least s d₁. Otherwise there is a monochromatic row and column, necessarily of the same color. A point of the opposite color sits in both a mixed row and a mixed column, giving at least d₂+d₁ from disjoint edge types.

Take floor(d/2) distinct internal edges and **replace each by its two incidences to the same ground**. For odd d add one further ground incidence. Each original crossing edge still gives one crossing after replacement, no matter which side contains ground. The only cuts without hidden vertices on both sides separate ground from all hidden vertices, and ground has degree d. Thus the repair is d-edge-connected. It attains the degree-sum lower bound on N+1 vertices. A ground multiplicity at a hidden site is at most d and can always be assigned to distinct anchor leaves. In each construction the edge between two anchor roots still has exactly d original reports, so the full bank has distance exactly d.

### Examples

- At d=3 with two hidden rows and s≥3 hidden columns, use the prism K₂ □ C_s. The exact count is 3s+2. This also holds when s=2 by the sparse formula. For instance five roots and five leaves need eight extra triangle reports if the crossed-anchor bank is retained.
- At d=4 with both hidden dimensions at least 3, use C_r □ C_s. The exact count is 2rs+2, with no parity condition on r or s.
- This does **not** price the unconstrained bank, which may redistribute the original reports as in [the shared-cycle construction](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md) or the [exact unrestricted distance-two theorem](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md).

This is a finite observation result for the named quaternionic model. It retains the prior per-measurement volume separation but does not construct arithmetic points or certify global heights.

```js
const cases=(()=>{
const complete=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const cycle=n=>Array.from({length:n},(_,i)=>[i,(i+1)%n]);
function product(r,s,G,H){
 const E=[];for(const [i,j] of G)for(let a=0;a<s;a++)E.push([i*s+a,j*s+a]);
 for(const [i,j] of H)for(let a=0;a<r;a++)E.push([a*s+i,a*s+j]);
 return E;
}
function insert(E,N,d){
 const t=d>>1,R=E.slice(t);
 for(let i=0;i<t;i++){const [x,y]=E[i];R.push([x,N],[y,N]);}
 if(d%2)R.push([0,N]);
 return R;
}
function check(E,N){
 let q=Infinity;for(let S=1;S<(1<<N);S++){
  const C=E.reduce((x,[i,j])=>x+(((S>>i)^(S>>j))&1),0);if(C<q)q=C;
 }return q;
}
let tests=0;
for(let r=1;r<=4;r++)for(let s=r;s<=6;s++){
 const N=r*s;if(N>15)continue;
 const E=product(r,s,complete(r),complete(s));
 for(let d=r+s-1;d<=r+s+2;d++){
  const R=E.slice();for(let v=0;v<N;v++)for(let i=r+s-2;i<d;i++)R.push([v,N]);
  if(check(R,N)!==d||R.length!==d*N-E.length)throw Error("sparse");
  tests++;
 }
}
for(let s=3;s<=7;s++){
 const N=2*s,R=insert(product(2,s,complete(2),cycle(s)),N,3);
 if(check(R,N)!==3||R.length!==3*s+2)throw Error("prism");
 tests++;
}
for(const [r,s,G,H,d] of [[3,3,cycle(3),cycle(3),4],[3,4,cycle(3),complete(4),5],[4,4,cycle(4),cycle(4),4]]){
 const N=r*s,R=insert(product(r,s,G,H),N,d);
 if(check(R,N)!==d||R.length!==Math.ceil(d*(N+1)/2))throw Error("product");
 tests++;
}
return tests;
})();
if(cases!==64)throw Error("replay count");
```

## The 8-by-8 fixed bank at distance three: 207 total

For r=s=5 the hidden graph has 25 vertices and ground adds one. The cubic lower bound is 39 additions. A rook snake closed through ground plus one perfect matching attains it. Number hidden vertices by 5·row+column starting at zero; 25 is ground. The cycle and matching are

    cycle 0 1 2 3 4 9 8 7 6 5 10 11 12 13 14 19 18 17 16 15 20 21 22 23 24 25
    matching 0-2 4-1 3-8 6-9 5-15 7-12 17-19 22-20 24-14 10-13 11-16 18-23 21-25

All internal edges are rook moves. The cycle contributes at least four edges to any cut which is not a single cyclic interval or its complement. An interval contributes two cycle edges. An odd interval automatically crosses the matching, and none of the 312 even nonempty proper cyclic intervals is closed under the displayed matching (there are 12 even sizes and 26 starts). Thus every cut has size at least three. The three edges at any vertex certify equality. The fixed base takes 3(28+28)=168 reads, so the exact retained-base total is **207**, sharpening the [paired-row upper bound 221](https://github.com/eliottcassidy2000/math/blob/b2b84882ff250641b89da5ec3a788deeb492e516/research/erdos-bsd-mixed-bank-paired-repair-rounding.md#scope-and-replay). It is not the unrestricted total: [the unrestricted paired extension](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) attains 168 by changing the base.

```js
const C=[0,1,2,3,4,9,8,7,6,5,10,11,12,13,14,19,18,17,16,15,20,21,22,23,24,25], Q=[[0,2],[4,1],[3,8],[6,9],[5,15],[7,12],[17,19],[22,20],[24,14],[10,13],[11,16],[18,23],[21,25]];
const pos=[], partner=[];
C.forEach((v,i)=>pos[v]=i);
const rook=(a,b)=>a===25||b===25||(a/5|0)===(b/5|0)||a%5===b%5;
for(let i=0;i<26;i++)if(!rook(C[i],C[(i+1)%26]))throw Error("snake");
for(const [a,b] of Q){
 const x=pos[a],y=pos[b],D=Math.abs(x-y);
 if(!rook(a,b)||D===1||D===25||partner[x]!==undefined||partner[y]!==undefined)throw Error("matching");
 partner[x]=y;partner[y]=x;
}
if(Q.length!==13)throw Error("matching size");
for(let i=0;i<26;i++)for(let l=2;l<26;l+=2){
 let crossing=false;for(let j=0;j<l;j++)if((partner[(i+j)%26]-i+26)%26>=l)crossing=true;
 if(!crossing)throw Error("two-edge cut");
}
```
