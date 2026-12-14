# Finite paired Tate torsion: moving the cyclotomic line does not enlarge collisions

[Infinite unmarked comparison](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) · [Atlas: pointwise tame rail](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587) · [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf).

Let K be a finite extension of Q_p, R=Z/ell^n, and choose the same primitive ell^n-th root to describe both pairings as taking values in the fixed target mu_(ell^n). Tate uniformization writes the geometric torsion G_K-action for a split Tate curve in paired coordinates as
```
M(g) = [[chi(g), k(g)], [0,1]],
[k] = [q] in H^1(G_K,R(1)) = K^×/(K^×)^(ell^n).
```
We forget the cyclotomic line as a subobject. Optionally remember just the point supplied by the chosen primitive root of order ell^r, where 0≤r≤n and r=0 means no mark. Then the exact isomorphism test is
```
[k'] = a² [k]  for some a in R^× with a ≡ 1 mod ell^r.
```
The isomorphism preserves the Weil pairing into the fixed target, and identifies the specified partial point if one is present. This concerns full geometric torsion and Galois action, not lists of points over fields that fail to realize the representation.

## Why a moving line produces no extra equivalence

Write a paired intertwiner A=[[a,b],[c,d]] with determinant one. Direct comparison yields, simultaneously for all g,
```
c k = c k' = c(chi−1) = 0,
a k − d k' = (chi−1)b.
```
Multiply the last relation by a and use ad=1+bc and ck'=0. The resulting equation is a² k−k'=(chi−1)ab, even if c≠0. If a were a nonunit then bc would be a unit, forcing c to be a unit. In that case both representations are trivial by the first relations: the identity intertwiner suffices. Otherwise a is a unit and gives the asserted square class. A marked point of order ell^r forces a≡1 and c≡0 modulo ell^r. Conversely, if the cohomology relation holds, write a² k−k'=(chi−1)t for some t in R. The upper triangular matrix with diagonal (a,a⁻¹) and upper-right entry t/a gives the required paired intertwiner and preserves that partial point.

A real ambiguity in the line remains. Put J=(chi(g)−1,k(g): all g)=(ell^t) in R. For J≠0, all free rank-one summands carrying chi with trivial quotient are exactly the slopes (1,c) for c∈Ann(J). In fact the chi condition is precisely cJ=0; c is then a nonunit, and any primitive vector with such a c has unit first coordinate. The quotient is trivial by the determinant. The ell^t slopes all occur via lower unipotent paired automorphisms. If J=0 the representation is trivial and all ell^n+ell^(n−1) lines work. So a line can genuinely move, not merely an eigenbasis inside it.

## How many digits does a partial root buy?

For odd ell, and 1≤r≤n, squaring maps the group of units congruent to 1 mod ell^r onto itself (the group has odd order). At ell=2, no mark and a mark of order 2 have the same scalar ambiguity: all unit squares are exactly units congruent to 1 mod 8, with the modulus truncated at 2^n. For 2≤r≤n, the squares of units congruent to 1 mod 2^r are exactly those congruent to 1 mod 2^(r+1), again truncated. Indeed v_2(a²−1)=v_2(a−1)+1 on this subgroup except at a=1, and counting the kernel {a:a²=1} in the subgroup gives equality with the stated image; for all odd units the first three digits follow by multiplying the two consecutive even numbers a−1,a+1 and the same kernel count. Thus a partial order-ell^r root has a precise residual rescaling group acting on the full class, not just on thickness.

For example over Q_17 at level 16, q=17² has trivial chi and inertia generates k in 2R, so there are two candidate cyclotomic lines. Its class is compatible with q^9 but not with q³ (compare valuations modulo 16). Over this same coefficient ring, at primitive Kummer content, a root of order 4 gives no greater rescaling restriction than no mark, whereas a root of order 8 kills the scalar ambiguity completely. Pointwise labeling all roots, as in the tame rail, is more than is necessary at this last dyadic step. No global arithmetic reconstruction or height estimate is claimed.

## Exact finite replay

The following enumerates paired changes of basis for two generators of upper triangular matrix data over seven finite local coefficient rings. The same identities do not require the generators to come from a particular local field. It checks 5,709 orbit/mark cases, including 40,884 visits to intertwiners with mobile lower-left entry.

```js
let checks=0, mobile=0;
for(const [p,n] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[5,1]]){
 const N=p**n, ar=Array.from({length:N},(_,i)=>i), mod=x=>((x%N)+N)%N;
 const units=ar.filter(a=>a%p), sl=[];
 for(const a of ar)for(const b of ar)for(const c of ar)for(const d of ar)
    if(mod(a*d-b*c)===1)sl.push([a,b,c,d]);
 const chars=[[1,1],[units.at(-1),1],[1,units[Math.min(p,units.length-1)]]];
 for(const [chi0,chi1] of chars)for(const u of ar)for(const v of ar){
   const c0=chi0-1,c1=chi1-1, actual=Array.from({length:n+1},()=>new Set());
   const key=(x,y)=>x*N+y;
   for(const [a,b,c,d] of sl){
     if(mod(c*c0)||mod(c*c1)||mod(c*u)||mod(c*v))continue;
     const x=mod(a*a*u-a*b*c0), y=mod(a*a*v-a*b*c1);
     if(mod(c*x)||mod(c*y)||mod(a*u-d*x-c0*b)||mod(a*v-d*y-c1*b)) {
       if(a%p)throw Error('conjugacy identity');
       continue;
     }
     if(c)mobile++;
     for(let r=0;r<=n;r++)if((a-1)%p**r===0&&c%p**r===0)actual[r].add(key(x,y));
     if(!c0&&!c1&&!u&&!v)for(let r=0;r<=n;r++)actual[r].add(0);
   }
   for(let r=0;r<=n;r++){
      const want=new Set();
      for(const a of units)if((a-1)%p**r===0)
         for(const t of ar)want.add(key(mod(a*a*u-t*c0),mod(a*a*v-t*c1)));
      if(want.size!==actual[r].size||[...want].some(z=>!actual[r].has(z)))throw Error('square class');
      checks++;
   }
 }
}
console.log(checks,mobile);
```
