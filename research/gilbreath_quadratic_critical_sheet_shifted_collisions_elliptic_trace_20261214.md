# Three shifted reads of a marked quadratic sheet recover an elliptic trace

[Shannon's same-target cubic histogram](https://github.com/eliottcassidy2000/math/commit/3d7fd63817c92633398a2b1c0acb553210221c33) describes how a marked odd-prime critical disk reduces to a unit times a square. Keep the shifts between targets as additional marks. The resulting two-target correlation is purely valuation-theoretic; three targets already recover a signed elliptic trace. This is a different construction from the [quintic Bring quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/6dc54eac522759339dfb2f64531c35c281c324e3), not an identification of the two curves.

Let R_e(t) count roots of x^2=t mod p^e, p odd. Put C_e(h)=sum_t R_e(t)R_e(t+h) and T_e(h,k)=sum_t R_e(t)R_e(t+h)R_e(t+k). At e=0 both equal 1. All formulas refer to ordered source tuples, allowing repeats.

## Pair read and good three-target reduction

For h nonzero modulo p^e and s=v_p(h)<e, C_e(h)=(s+1)(p-1)p^(e-1); C_e(0)=p^e+e(p-1)p^(e-1). Indeed, the difference of two squares factors into two independent coordinates because p is odd. For each possible valuation of the first factor, the number of pairs is (p-1)p^(e-1), plus the zero first factor only for target 0.

If 0,h,k are distinct mod p, the exact result is

    T_e(h,k)=p^(e-1)(p-3-a_p(E_(h,k))),
    E_(h,k): Y^2=X(X+h)(X+k).

For e=1 expand the product of three factors 1+chi(t+offset). The single character sums vanish. Each of the three pair sums is -1, as follows from the pair formula and expansion of two factors. The last sum is -a_p by direct point counting (one point at infinity). This is the usual [Legendre-type character-sum read](https://www.math.princeton.edu/~nmk/newratio30.pdf), allowing a quadratic twist. To lift, use the two equations z_1^2-z_0^2=h and z_2^2-z_0^2=k. At most one z_i is zero modulo p, so their derivative matrix has rank two. At every step each solution has exactly p lifts, by solving two independent linear equations in three new digits.

Example at p=7: the offset triples (0,1,3) and (0,1,5) give 8 and 0, respectively, at e=1, or 56 and 0 at e=2. All their pair offsets are units, so all pair reads coincide at every precision. The traces are -4 and +4. Multiplying the first offset set by the nonsquare 5 gives the second set up to permutation, accounting for the opposite signs by twisting.

## Exact recursion in the collision charts

In the double-cluster case, translate and permute so h=0 mod p and k is a unit. Put b=chi(k). The smooth count level one is 2(p-2-b): for t nonzero, (1+chi(t))^2=2(1+chi(t)), and subtract the t=0 term from the pair read with unit shift k. Thus

    T_e(h,k)=2(p-2-b)p^(e-1) + (1+b) D_e(h),
    D_1(h)=1,
    D_e(h)=0 if e>=2 and p^2 does not divide h,
    D_e(h)=p^2 C_(e-2)(h/p^2) otherwise.

The singular residue has z_0=z_1=0 mod p while z_2 has 1+b freely lifting unit roots; scaling z_0 and z_1 by p leaves one unconstrained high digit each. If all three offsets coincide modulo p, then

    T_e(h,k)=4(p-1)p^(e-1) + U_e(h,k),
    U_1(h,k)=1,
    U_e(h,k)=0 if e>=2 and either shift is not divisible by p^2,
    U_e(h,k)=p^3 T_(e-2)(h/p^2,k/p^2) otherwise.

At level one the nonzero square residues each give eight smooth triples. At the singular all-zero residue scale all three sources by p and keep their free high digits. This terminates with either a good trace, a pair count, or an immediate cutoff.

## Back to the marked disk

For the critical sheet explicitly identified in the [odd-prime cubic normal form](https://github.com/eliottcassidy2000/math/commit/3d7fd63817c92633398a2b1c0acb553210221c33), write the local output as c+u w^2 with w in p Z_p and u a unit after the isometric change of source coordinate. For e>=2 only offsets h,k divisible by p^2 can share the sheet's target support. On those offsets the shifted triple read of the marked sheet is exactly p^3 T_(e-2)(h/(u p^2),k/(u p^2)), with division interpreted in the appropriate residue ring. The constant critical target is translated out and the three free high source digits give p^3. The unmarked cubic has additional smooth branches that this statement deliberately does not include. Neither this wheel count nor the Bring calculation prescribes consecutive primes.

## Replay

Direct histograms match the formulas on 40,867 pairs of shifts:
```js
const mod=(x,m)=>((x%m)+m)%m;
function hist(m){const n=Array(m).fill(0);for(let x=0;x<m;x++)n[x*x%m]++;return n}
function chi(x,p){x=mod(x,p);if(!x)return 0;for(let i=1;i<p;i++)if(i*i%p===x)return 1;return -1}
function pair(p,e,h){if(!e)return 1;let v=0,k=h;while(v<e&&k%p===0){v++;k/=p}
 return (p-1)*p**(e-1)*(v===e?e:v+1)+(v===e?p**e:0);}
function triple(p,e,h,k){
 if(!e)return 1;
 if(h%p&&k%p&&(h-k)%p){
  let s=0;for(let x=0;x<p;x++)s+=chi(x*(x+h)*(x+k),p);
  return p**(e-1)*(p-3+s);
 }
 if(h%p===0&&k%p===0)
  return 4*(p-1)*p**(e-1)+(e===1?1:h%(p*p)===0&&k%(p*p)===0?p**3*triple(p,e-2,h/(p*p),k/(p*p)):0);
 if(k%p===0)[h,k]=[k,h];
 else if(h%p!==0)[h,k]=[k-h,-h];
 const b=chi(k,p);
 return 2*(p-2-b)*p**(e-1)+(1+b)*(e===1?1:h%(p*p)===0?p*p*pair(p,e-2,h/(p*p)):0);
}
let checks=0;
for(let [p,E] of [[3,4],[5,3],[7,2],[11,2]])for(let e=1;e<=E;e++){
 const m=p**e,R=hist(m);
 for(let h=0;h<m;h++)for(let k=0;k<m;k++){
  let N=0;for(let x=0;x<m;x++)N+=R[x]*R[(x+h)%m]*R[(x+k)%m];
  if(N!==triple(p,e,h,k))throw Error([p,e,h,k,N,triple(p,e,h,k)]);
  checks++;
 }
}
console.log({checks},Array.from({length:5},(_,i)=>[i+2,triple(7,1,1,i+2)]));
```
