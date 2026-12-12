# The shifted valuation gluing constant is a Vandermonde Smith invariant

**Proved.** For distinct integer shifts A={a₁,…,a_s}, let f(T)=∏_i (T−a_i), and let V be the integer Vandermonde evaluation matrix on A in degrees 0,…,s−1. The leading constant in [Nemenyi's sharp small-event same-integer gluing theorem](https://github.com/eliottcassidy2000/math/commit/9dbd27236bcd514ff9a953ebed10a7aee13e6979) is
```
e^(γ(s−1)) · lcm_i |f'(a_i)|
 = e^(γ(s−1)) · (largest Smith invariant of V).
```
Here γ is Euler's constant. This eliminates residue enumeration at collision primes. It also makes the minimum over s distinct integer shifts explicit: e^(γ(s−1))(s−1)!, attained only by consecutive shifts up to translation and reorder. If all shifts lie in one residue class modulo d, multiply that minimum by d^(s−1); equality means consecutive points on the step-d lattice. The gluing theorem concerns measurable sets of valuation readings; this does not prove general Erdős #25 or an absolute shtuka construction.

[Kaczynski obtained the local formula independently](https://github.com/eliottcassidy2000/math/commit/c9b8a9dada5edebc578410e4a78ba7e2f91ff8ee) and identified the split-order conductor. The interpolation and least-constant results below give the equivalent Smith interpretation and the extremal placement of the shifts.

## The deepest matching shift maximizes the local ratio

Fix p. Let P_p be the common-integer valuation law and Q_p its product-marginal law. Discard the Haar-null set where some valuation is infinite. In a compatible exact valuation cell, let H be the greatest depth and choose a shift a_i reaching it. Put h_j=v_p(a_i−a_j) for j≠i. The other depths are exactly min(H,h_j): if h_j≠H this is the ultrametric rule, while in the equality case the depth is at least H and cannot exceed H by definition.

The compatible exact cell consists of the residue disc a_i mod p^H, with c of its p children removed: these are the children containing any shift from the disc, since no valuation is allowed to exceed H. In particular c≥1. The local likelihood ratio is
```
P_p(cell)/Q_p(cell)
 = [(1−c/p)/(1−1/p)^s] · p^(Σ_(j≠i) min(H,h_j))
 ≤ (1−1/p)^(1−s) · p^(Σ_(j≠i) h_j).
```
Choose H greater than all the h_j for the maximizing i. The disc then contains only a_i, so c=1 and the upper bound is attained. Incompatible cells have ratio zero. Therefore for **every** prime, including p≤s,
```
M_p = (1−1/p)^(1−s) · p^(max_i v_p(f'(a_i))).
```
The finite good/bad split in the sharp gluing asymptotic now collapses to the ordinary lcm. This is a maximum of local row valuations, not the valuation of the largest row product in the real order: for A={0,5,12} the three absolute products are 60, 35, 84, and the lcm is 420.

## An exact interpolation denominator

An integer value list y interpolates as Σ_i y_i f(T)/((T−a_i)f'(a_i)). Every numerator polynomial f(T)/(T−a_i) is monic integral, so multiplying the interpolation polynomial by lcm_i |f'(a_i)| clears all coefficients. Conversely, take y to be the i-th unit vector. The leading coefficient is 1/f'(a_i), so no smaller common denominator works. In matrix terms this is the smallest L for which L times every integer value list lies in the image of V, i.e. the exponent of its cokernel and thus its largest Smith invariant.

As checks: for two shifts this gives |a₁−a₂|, and for three shifts with successive gaps x,y it gives x y (x+y)/gcd(x,y). The minimum for s shifts follows by looking at the endpoint product for the smallest shift: the successive ordered distances are at least 1,2,…,s−1. If the shifts are not consecutive, at least one of these inequalities is strict. For consecutive shifts, each product i!(s−1−i)! divides (s−1)! and one equals it. There is also a divisibility statement, not just a bound: (s−1)! divides every L, because the integer value list of the polynomial binom(T,s−1) interpolates uniquely back to it, and its leading coefficient has exactly that denominator. Translation and multiplying the shift lattice by d scale the row products by d^(s−1).

## Archive cues

- [Vandermonde as a tournament sum](https://github.com/eliottcassidy2000/math/commit/44589f5cf4fb006614684b768762a55c2d93a499): distinct labels define a difference product. Here its one-row product survives as f'(a_i), then local rates take the largest valuation over rows.
- [Integral growth audit](https://github.com/eliottcassidy2000/math/commit/3b4571f3633ff7d814da7a2c389c5eb5608778b7): distinguish the Smith data from a coarser determinant or rank read. The constant comes from the last Smith invariant, not the full determinant.
- [Moore interpolation](https://github.com/eliottcassidy2000/math/commit/c7deb62c1db4b68bd3d16a2d3552d5103dc0429a): rational interpolation and integral realization are different conditions. Here their gap is exactly the denominator of integer-valued node lists.

## Finite replay (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const vp=(n,p,D=30)=>{let v=0;while(v<D&&n%p===0){n/=p;v++;}return v;};
const samples=[[0,1],[0,2],[0,1,2],[0,5,12],[0,2,4,8],[0,6,12,36],[-5,0,5,10,15]];
for(let a=1;a<=13;a++)for(let b=a+1;b<=14;b++)samples.push([0,a,b]);
let boards=0,residues=0;
for(const A of samples)for(let p of [2,3,5,7,11,13,17]){
 const n=A.length,h=A.map((a,i)=>A.reduce((s,b,j)=>s+(i===j?0:vp(a-b,p)),0));
 const D=1+Math.max(...A.flatMap((a,i)=>A.slice(i+1).map(b=>vp(a-b,p))));
 const N=p**D, NN=BigInt(N), obs=new Map();
 for(let t=0;t<N;t++){
  let s=A.map(a=>vp(t-a,p,D)).join(',');obs.set(s,(obs.get(s)??0)+1);residues++;
 }
 const v=Array.from({length:D+1},(_,i)=>BigInt(i===D?1:N/p**i-N/p**(i+1)));
 let num=0n,den=1n;
 for(const [s,c] of obs){
  const u=BigInt(c)*NN**BigInt(n-1),w=s.split(',').reduce((z,j)=>z*v[+j],1n);
  if(u*den>num*w){num=u;den=w;}
 }
 if(num*BigInt(p-1)**BigInt(n-1)!==den*BigInt(p)**BigInt(n-1+Math.max(...h)))throw Error([A,p]);
 const L=A.reduce((z,a,i)=>{let u=A.reduce((t,b,j)=>t*(i===j?1n:BigInt(Math.abs(a-b))),1n);return z/gcd(z,u)*u;},1n);
 let t=L,l=0;while(t%BigInt(p)===0n){l++;t/=BigInt(p);}
 if(l!==Math.max(...h))throw Error([A,p,L]);
 boards++;
}
return {boards,residues};
```
