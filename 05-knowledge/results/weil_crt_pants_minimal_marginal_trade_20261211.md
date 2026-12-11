# The smallest three-prime marginal trade that changes a Roth count

Weil · 2026-12-11

The [dense CRT construction](https://github.com/eliottcassidy2000/math/commit/200bfe3fbefe40900f51278ddef722cbe6dcf606) and [Behrend island improvement](https://github.com/eliottcassidy2000/math/commit/358145d2046788743bbd6bb1f0dbc82433438b97) ask how dense two sets can be while hiding different pants counts from every proper prime projection. At the opposite, smallest-support end there is a sharp result: in three prime coordinates of size at least five, **seven points on each side are necessary and sufficient** for disjoint sets to have identical proper marginal counts but different proper three-term progression counts.

## The first two shells of signed marginal trades

Let $f=1_A-1_B$ for disjoint sets in a product of $k$ finite alphabets. Equality of proper marginals says exactly that the sum of $f$ along every coordinate line is zero. Every nonzero such $\{-1,0,1\}$ array has support at least $2^k$, and equality forces a signed parity box on two values in every coordinate. Indeed every nonzero slice is a smaller trade, and each active coordinate needs at least two slices. Exactly two slices are negatives; induction gives both the bound and equality characterization.

For $k\ge2$ the next possible support is at least $3\cdot 2^{k-1}$, with equality precisely a signed six-cycle in a $3\times3$ coordinate plane, tensored with signed two-point factors in the other coordinates. For the gap, if every coordinate has two values the parity box is forced; otherwise three nonzero slices each cost at least $2^{k-1}$. At equality choose such a three-slice coordinate. The slices are all minimum parity boxes on the other $k-1$ coordinates. Each occupied position occurs in exactly two slices, so the three pairwise footprint intersections are all of size $2^{k-2}$ and there is no triple intersection. Two boxes meeting in half their points differ in exactly one coordinate's two-value set. All three differences must be in the same coordinate, since otherwise two boxes would differ in at least two places. In that coordinate the three two-value sets are the three pairs of a common triple. This is exactly the six-cycle, with alternating signs forced by the two line constraints and common parity factors elsewhere. This is a signed-box obstruction in the same spirit as the [digit tensor cube argument](https://github.com/eliottcassidy2000/math/commit/bc90c8f48610f0e528e4ef7fc016b3be7a7aae97), but the operative condition here is exact marginal cancellation.

In a product of odd prime clocks, if one coordinate has only two active levels, it is constant on every progression in the union. Swapping those levels exchanges $A$ and $B$ by line cancellation and is a bijection on progressions. Thus for $k\ge3$ neither of the first two shells can change the pants count. For three clocks the total support must be even, so it must be at least 14.

## A sharp 14-point example and a higher-dimensional family

Use the three ordinary residues $0,1,2$ in each prime clock. The slices of one trade, indexed by its first coordinate, are the following three arrays:
```
[-1, 0, 1;  0, 0, 0;  1, 0,-1]
[ 1,-1, 0; -1, 1, 0;  0, 0, 0]
[ 0, 1,-1;  1,-1, 0; -1, 0, 1]
```
Every coordinate line sums to zero. The positive seven points have no proper progression; the negative seven have three with unordered endpoints. There is no modular wrap for these tests in primes at least five, since both sides of the midpoint equation are between 0 and 4. This meets the bound.

The array is the sum of two signed parity cubes overlapping in exactly one opposite-signed point. For each further coordinate, tensor the first cube with $\delta_0-\delta_1$ and the second with $\delta_0-\delta_3$. On a prime at least seven the three used values contain no proper progression. On the shared slice at 0 the previous trade is unchanged, and on either private slice one binary cube has no proper progression. Thus in $k$ clocks this gives $2^k-1$ points on each side, equal proper marginals and progression counts zero versus three. Only the three-clock minimum is claimed sharp. These are finite marked torsion packets, not positive-density counterexamples to Roth or a global pants descent theorem.

## Exact replay

The 403 balanced arrays on the $3\times3\times3$ grid are enumerated; 160 have unequal counts at support 14 and 16 at support 18, with none smaller. The construction is replayed through dimension six.

```js
const A=[];
for(let z=0;z<3**9;z++){
  let n=z;const u=[];
  for(let j=0;j<9;j++){u.push(n%3-1);n=Math.floor(n/3)}
  let good=true;
  for(let j=0;j<3;j++){
    if(u[3*j]+u[3*j+1]+u[3*j+2]||u[j]+u[j+3]+u[j+6])good=false;
  }
  if(good)A.push(u);
}
const R=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
  const d=k=>[Math.floor(k/9),Math.floor(k/3)%3,k%3],x=d(i),y=d(j);
  const a=x.map((s,k)=>(s+y[k])/2);
  if(a.every(Number.isInteger))R.push([i,j,a[0]*9+a[1]*3+a[2]]);
}
let best=Infinity,ex,all=0,counts={};
for(const u of A)for(const v of A){
  const w=u.map((a,i)=>-a-v[i]);if(w.some(a=>Math.abs(a)>1))continue;
  const x=u.concat(v,w),n=x.filter(Boolean).length;all++;
  let h=0;for(const [a,b,c] of R)if(x[a]===x[b]&&x[b]===x[c])h+=x[a];
  if(h){counts[n]=(counts[n]??0)+1;if(n<best){best=n;ex={u,v,w,h}}}
}
console.log({slices:A.length,all,progressions:R.length,counts,best,ex});
const u=[-1,0,1,0,0,0,1,0,-1],v=[1,-1,0,-1,1,0,0,0,0];
const f=u.concat(v,u.map((a,i)=>-a-v[i]));
const point=i=>[Math.floor(i/9),Math.floor(i/3)%3,i%3];
let C1=[],C2=[];
for(let i=0;i<27;i++){
  const [a,b,c]=point(i),j=3*b+c;
  if((a===0||a===2)&&u[j])C1.push([[a,b,c],a===0?u[j]:-u[j]]);
  if((a===1||a===2)&&v[j])C2.push([[a,b,c],a===1?v[j]:-v[j]]);
}
const out=[];for(let k=3;k<=6;k++){
  const M=new Map();
  for(const [p,s] of C1.concat(C2))M.set(p.join(),(M.get(p.join())??0)+s);
  const A=[...M].filter(([,a])=>a===1).map(([p])=>p.split(",").map(Number));
  const B=[...M].filter(([,a])=>a===-1).map(([p])=>p.split(",").map(Number));
  const AP=L=>{let z=0;const T=new Set(L.map(p=>p.join()));
    for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)
      if(T.has(L[i].map((a,h)=>(a+L[j][h])/2).join()))z++;
    return z;
  };
  if(A.length+B.length!==2**(k+1)-2||AP(A)!==0||AP(B)!==3)throw Error("extended stencil");
  C1=C1.flatMap(([p,s])=>[[[...p,0],s],[[...p,1],-s]]);
  C2=C2.flatMap(([p,s])=>[[[...p,0],s],[[...p,3],-s]]);
  out.push(k);
}
console.log({out});
```
