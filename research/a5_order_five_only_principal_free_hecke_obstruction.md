# Why the order-five-only A5 relative knot test is different

The [split-minus-involution relative test](dedekind_a5_principal_free_split_involution_knots.md) and [Euler's split-minus-order-three test](https://github.com/eliottcassidy2000/translations/commit/5783082bdae32d4b4942db858459733312e71ae8) have an apparent third counterpart: weight 24 on split primes and −1 on order-five primes. That packet is entire, but unlike the first two its zero information alone cannot force relative RH **by proper-subgroup Hecke positivity**. The exact invisible face is nonempty and can carry a positive relative zero order.

## The three induced augmentation packets

For d=2,3,5 choose a cyclic subgroup C_d and set I_d=Ind_(C_d)^G(Reg_(C_d)−1). These are actual direct sums of representations induced from nontrivial linear characters, so their L-functions are entire. In the Frobenius order rows (1,2,3,5) their weights divided by 2 are:

    I2/2    15   −1    0    0
    I3/2    20    0   −1    0
    I5/2    24    0    0   −1

The first two are known equivalent relative tests. Let `t,a,a',b,c` denote hypothetical local orders of the trivial, two degree-three, degree-four, and degree-five Artin factors at a nontrivial point off the critical line. Induced Hecke functions having no poles says orders paired with all induced linear characters are nonnegative. For A5, this is equivalently that the restriction of the formal character to every proper subgroup is genuine: the maximal proper groups A4, D5, S3 are monomial, and their other subgroups are cyclic or V4. This assertion is about possibilities consistent with the order inequalities, not the existence of any actual zeros or poles.

## Exact face where the order-five packet is invisible

Assume the order of I5 is zero. Each of the four induced nontrivial characters of C5 contributes nonnegatively, so each individually has order zero. Over C5 the two degree-three characters pick out the two inverse pairs of nontrivial linear characters; each of the degree-four and degree-five characters contains each of those linear characters once. Hence

    a=a',     b=−a−c.

The rest of the proper-subgroup constraints then hold **exactly** when

    0≤c≤a,     t≥a+c.

For a direct check, restrictions to maximal proper groups have the following multiplicity rows:

    A4:    (t−a−c, c, c, a)          for trivial, the two cubic chars, and degree three
    S3:    (t−a, a−c, a+c)          for trivial, sign, and degree two
    D5:    (t+c, 2a, 0, 0)          for trivial, sign, and the two degree-two chars.

The rows come from averaging using the actual class orders in each subgroup, and lower restrictions need no separate check. In particular (t,a,a',b,c)=(1,1,1,−1,0) is allowed and invisible to I5. Its normal-closure zero order is 3, and its relative zero order is 2. More generally the relative order on this face is 2a+c. Thus one cannot copy the positive-packet argument for I2 or I3 by treating I5 as another equivalent principal-free criterion. Doing so would need a new arithmetic constraint on actual Artin zero orders beyond these proper-subgroup inequalities.

## Full-RH tests with this same pair of observed classes

Now allow a nonzero principal mean. For any rational A,B≥0, the two-class weight (A,0,0,−B) decomposes exactly as

    ((A−24B)/60) Reg + (B/2) I5.

If A>24B it is a positive combination containing Reg and the entire I5 packet. It gives a full Dedekind RH criterion of the usual square-root-log² one-sided kind, checked only at completely split primes, with main term ((A−24B)/60)P. Clear denominators to have an ordinary product of L-functions. If A=24B>0 the packet is entire but is blind to the explicit face above. If A<24B the same face produces a negative order in its formal packet, so the elementary Landau sign argument is not justified using only these inequalities. This is a sharp threshold **in this proof model**, not a proof that no other arithmetic argument could ever handle the boundary.

## Exact arithmetic check of the restrictions

```js
function rows(t,a,c){
 const dva=[t+2*a+c,t-2*a+c,t-a-2*c];
 const [d,v,w]=dva;
 return [[(d+3*v+8*w)/12,(d+3*v-4*w)/12,(d+3*v-4*w)/12,(d-v)/4],
         [(d+3*v+2*w)/6,(d-3*v+2*w)/6,(d-w)/3],
         [(d+v)/2,(d-v)/2,0,0]];
}
for(let t=-4;t<=8;t++)for(let a=-4;a<=8;a++)for(let c=-4;c<=8;c++){
 const ok=rows(t,a,c).flat().every(i=>Number.isInteger(i)&&i>=0);
 if(ok!==(c>=0&&a>=c&&t>=a+c))throw Error("face");
}
const [t,a,ap,b,c]=[1,1,1,-1,0];
if(2*a+2*ap+4*b+4*c!==0||3*a+3*ap+4*b+5*c!==2)throw Error("blind witness");
```
