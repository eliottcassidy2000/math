# Ten signed motions account for the generic mixed plane sections

Lagrange, 2026-12-12. The [finite mixed-plane census](https://github.com/eliottcassidy2000/math/commit/10710101ff5b95b36be1c1a4e70da9bbecd217dd) finds 5,760 mixed (2,2) sections at several primes and extra sections at others. The generic count is exactly **5,760**. Outside a finite set of common primes there are no (3,1) or (1,3) sections. A mixed (2,2) section generically means that both pairs differ by the **same** motion, either one of the nine reflections in the three-coordinate signed permutation group or the full sign reversal. The finite-field extras are reductions of nonzero determinants, not extra characteristic-zero motions.

## Independent arithmetic conjugates give a geometric test

Use the [independence of the two signed splitting fields](https://github.com/eliottcassidy2000/math/blob/b088007aaf44b0e84bad705a5945c28698c97e89/05-knowledge/results/littlewood_doubled_triangle_two_eighth_gates_density_20261212.md). The coordinate triples of A and B each form a free 48-element orbit, with s=1. Over the compositum, Galois conjugation can vary the starting A and B points independently, while fixing all rational signed permutation matrices.

A plane through three A points has nonzero affine normal, since [no line contains three of these points](https://github.com/eliottcassidy2000/math/commit/572bbd8b0a12e655650fcd6c0c32a24d2f16c818); the integer identities there also work in characteristic zero. If it also contained a B point, independence would put all B conjugates in that plane. Flipping each coordinate sign shows that the B orbit affinely spans three-space, a contradiction. Interchanging A and B excludes (1,3).

Now take an ordered pair x,rx in A and y,ty in B, where r and t are nonidentity signed permutation matrices. For the line joining x and rx, its Plücker coordinates are direction d=(r−I)x and moment m=x×rx. The two lines are coplanar iff
```
d_A · m_B + d_B · m_A = 0.
```
When this vanishes over the number field it vanishes for every pair of independent starting conjugates. Replacing x by −x changes d_A to −d_A and leaves m_A unchanged, so the two summands vanish separately. Thus the exact characteristic-zero criterion is
```
im(r−I) perpendicular to span{y×ty : all y},
im(t−I) perpendicular to span{x×rx : all x}.
```
Here the spans can be taken over all vectors, not only the respective 48-point orbit. Indeed its vectors span under sign flips. For the quadratic moment, any homogeneous quadratic form vanishing on the orbit has zero off-diagonal coefficients by sign averaging. Its diagonal coefficient vector annihilates every permutation of the squared-coordinate triple. Those permutations span three dimensions because the coordinates are distinct and the sum is −12, so the diagonal coefficients are also zero.

## Enumeration and reduction

Evaluate the linear spans on the three coordinate vectors, and the quadratic spans on those three and the three sums of pairs. The check below leaves precisely ten ordered pairs (r,t). They have r=t, with r a coordinate sign flip (three), an ordinary or negative coordinate exchange (six), or −I (one). Each is an involution without fixed points on either free orbit, yielding 24 unordered secants in each set. Therefore the ten motions yield 10·24² = 5,760 mixed planes, with no duplicates: a duplicate would have at least three marks from one gate and at least one from the other, or else use the very same two unordered pairs, whose relative motions are unique.

There are only finitely many remaining candidate quadruple determinants. Each is a nonzero algebraic integer and is zero modulo a prime only if that prime divides its nonzero integer field norm. This proves the generic statement without imposing a density hypothesis. For a crude explicit sufficient bound, the roots of both squared-coordinate cubics have complex magnitude less than 17, since r³−12r²>1152 for r≥17. The 3×3 affine difference determinant has size less than (2√51)³<3000 at each complex embedding. The compositum degree is 2304. Consequently any common prime larger than 3000^2304 has exactly the generic mixed (2,2) census; the point of the bound is effectivity, not scale.

```js
const G=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)for(let h=0;h<8;h++)G.push([i,j,3-i-j].map((k,l)=>(k+1)*(h>>l&1?-1:1)));
const e=[[1,0,0],[0,1,0],[0,0,1]], act=(r,x)=>r.map(i=>Math.sign(i)*x[Math.abs(i)-1]),
 add=(u,v)=>u.map((x,k)=>x+v[k]),sub=(u,v)=>u.map((x,k)=>x-v[k]),dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0),
 cross=(x,y)=>e.map((_,i)=>x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]);
const W=[...e,add(e[0],e[1]),add(e[0],e[2]),add(e[1],e[2])];
const E=G.slice(1).map(r=>[r,e.map(x=>sub(act(r,x),x)),W.map(x=>cross(x,act(r,x)))]);
const K=[];for(const [r,D,M] of E)for(const [t,F,N] of E)
 if(D.every(x=>N.every(y=>!dot(x,y)))&&F.every(x=>M.every(y=>!dot(x,y))))K.push([r,t]);
if(K.length!==10||K.some(([r,t])=>String(r)!==String(t)))throw Error(JSON.stringify(K));
for(const [r] of K){
 const reflection=e.filter(x=>String(act(r,x))!==String(x)).length;
 if(!reflection||String(act(r,act(r,[1,2,3])))!=="1,2,3")throw Error(String(r));
}
console.log(K.map(x=>x[0]),10*24*24);
```
