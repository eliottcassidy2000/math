# Erdős #7: switching primaries and the five-label exception

**PROVED necessary conditions.** Assume a hypothetical finite distinct odd covering system with \(v_3(Q)\le2\), and a live ternary leaf with exactly five distinct extra labels after keeping one per \(3\)-free cofactor. There is at most one such leaf by [Heraclitus's five-label classification](erdos7_shallow_ternary_five_label_classification_20261210.md); its extras are \((5,5,7,7,q)\) or \((5,5,7,35,35)\).

1. In the first pattern, \(q\) is confined to the explicit list below, with largest value **245**. Both labels at \(q\) avoid *all* original mod-5 or mod-7 labels whenever the corresponding prime divides \(q\). In the second pattern, all three mod-35 labels lie in the two rows and five columns not occupied by any original mod-5 or mod-7 label.
2. On at least \(307/4200\) of the full \(5\)- and \(7\)-adic charts of the leaf, **eight** extra labels are needed after projecting both primes away. At least **seven** of these extras must come from genuinely different original \(3\)-free moduli that collapse to the same \(210\)-free cofactor. For the \(35,35\) pattern the corresponding bounds are \(19/168\) of charts and **eight** such extras. There is no cap on 5- or 7-adic depth.

These are instructions for narrowing a search, not a disproof of unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7). [Shannon's later ternary-block count](https://github.com/eliottcassidy2000/math/commit/6279f0b74db38681f35b7a450847378269598f11) concerns a different projection.

## 1. Primaries can be chosen adversarially

The [primary-only distortion argument](erdos7_weighted_ternary_collision_debt_erdos_20261210.md) works for **every** choice of one kept label per cofactor. Set \(u=w(5)=4/15\), \(v=w(7)=10/49\), and \(D=1463/2000\). If one of the \(q\) labels in the first pattern hits a residue of one of the three original rules at \(p=5\) or \(7\), with \(p\mid q\), choose that \(p\)-rule and that \(q\)-rule both as extras. The \(q\)-extra lies inside the \(p\)-extra and pays zero additional mass. The other four extras then pay at most \(1-(1-2u)(1-2v)<D\), contradiction. The containment is an exact congruence containment independent of the distorted measure.

For the \(35,35\) pattern there are three original labels at modulus 35 and two at 7. If any mod-35 label hits an original mod-5 row or mod-7 column, again choose that overlapping pair as extras. Then the entire extra union has mass at most \(1-(1-2u)(1-v)+uv<D\). Thus all three mod-35 labels avoid all those rows and columns.

## 2. The list for the last cofactor

Put \(A=2u\), \(B=2v\). The two pure mod-5 extras and the two pure mod-7 extras have union mass at most \(A+(1-A)B=76/105\). For a \(q\)-extra, the following upper increment over this bound is valid:
\[
 w(q)(1-A)^{\mathbf1_{5\nmid q}}(1-B)^{\mathbf1_{7\nmid q}}.
\tag{1}
\]
When \(q\) is coprime to 35, condition on both full coordinates; the conditional mass of its class is at most \(w(q)\). If \(7\mid q\) but \(5\nmid q\), first condition on the 5-coordinate. Outside the two mod-5 extras, both the mod-7 slabs and the \(q\)-cylinder may be charged at their conditional caps, giving \(B+w(q)\). If \(5\mid q\) but \(7\nmid q\), write \(q=5^e d\). Given the 5-coordinate, the \(q\)-condition on \(d\) has cap \(w(d)\) even after specifying the 7-coordinate. If the \(5^e\)-condition is live and neither mod-5 extra was hit, the conditional union bound there is \(B+(1-B)w(d)\), rather than \(B+w(d)\). Integrate the \(5^e\)-cylinder using its cap \(w(5^e)\), and bound the remaining pure union by \(A+(1-A)B\). Finally, if both primes divide \(q\), simply charge \(w(q)\). These comparisons use conditional caps, not product independence.

Since the total has to exceed \(D\), the following lists exhaust the possible \(q\) (excluding 5 and 7):
\[
\begin{array}{c|l}
\gcd(q,35)&q\\ \hline
1&11,13,17,19,23,29,31,37,41,43,47,53\\
5&25,55,65,85,95,115,145\\
7&49,77,91,119\\
35&35,175,245 .
\end{array}
\]
The replay compares (1) to \(D-76/105\) by exact arithmetic. Beyond 2000, \(w(q)\le q^{-3/4}\) from the [prime-slab estimate](erdos7_shallow_ternary_prime_slab_debt_erdos_20261210.md) is already too small.

## 3. Reproject at the uncovered full charts

Use Haar measure on the full joint \(5,7\) chart of the fixed ternary leaf. In any chart matching none of the live \(5,7\)-smooth rules, the only surviving projected moduli are \(d>1\) coprime to \(2,3,5,7\). For the first pattern the complement of the original mod-5 and mod-7 rules occupies \(8/35\). One copy of each remaining nontrivial smooth cofactor \(5^e7^f\) with \(e+f\ge2\) costs at most
\[
 (1-1/5)^{-1}(1-1/7)^{-1}-1-1/5-1/7=97/840
\]
in total by a union bound. The only further possible smooth label is the extra \(q\)-label, costing at most \(1/25\) if smooth. Thus at least \(8/35-97/840-1/25=307/4200\) of the full charts are not covered by any smooth rule. For the second pattern the starting complement is \(10/35\); now there are two extra smooth labels at 35, so the uncovered fraction is at least \(10/35-97/840-2/35=19/168\). No restriction on high digits is used.

At such a chart, select one primary per distinct projected \(d\) again. The [same all-prime computation](erdos7_weighted_ternary_collision_debt_erdos_20261210.md#exact-replay-nodejs) starting at 11 (replace the prime loop's `pp>=5` by `pp>=11`, retain the displayed schedule and check the new total) gives primary mass at most \(0.016270159645414256618401\). The finite part is \(0.015939433259765049856123\), the Rosser tail \(0.000330726385649206762278\), and every extra label weighs at most \(w(11)=10/77\). Seven extras cost at most \(70/77\), so at least eight are required.

For fixed \(d\) let \(g_d\) be the number of **different original live \(3\)-free cofactors** that survive the full chart and strip to \(d\), and let \(k_t\) be the number of distinct surviving labels within such an original cofactor \(t\). Merging equal labels after projection can only decrease the extra count, giving an upper bound \((g_d-1)_++\sum_{t\mapsto d}(k_t-1)_+\) on those extras. The nonsmooth \(q\) in the first pattern can supply at most one extra through its own repeated labels. In the second pattern the original repeats were all smooth and none survive. Hence \(\sum_d(g_d-1)_+\) is at least seven in the first pattern, at least eight when all original repeats were smooth. This counts excess distinct original cofactors grouped at common \(d\), not a claim that seven different projected \(d\)'s repeat. Further coupling this requirement across full charts remains open.

## Exact cofactor-list replay

```js
const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const neg=([a,b])=>[-a,b];
const inv=([a,b])=>[b-a,b];
const lt=([a,b],[c,d])=>a*d<b*c;
const A=F(8,15), B=F(20,49), base=inv(mul(inv(A),inv(B)));
const D=add(F(1463,2000),neg(base));
if(2000n**3n*D[0]**4n<=D[1]**4n)throw Error('cofactor cutoff');
const w=q=>{
 let x=q,n=1n,d=BigInt(q);
 function take(p){
   n*=1000n;d*=BigInt(p===5?750:p<25?700:p<100?670:600);
 }
 for(let p=5;p*p<=x;p++)if(x%p===0){
   take(p);while(x%p===0)x/=p;
 }
 if(x>1)take(x);
 return [n,d];
};
const lists=[[],[],[],[]];
for(let q=11;q<=2000;q+=2)if(q%3){
 let charge=w(q);
 if(q%5)charge=mul(charge,inv(A));
 if(q%7)charge=mul(charge,inv(B));
 if(!lt(charge,D))lists[+(q%5===0)+2*+(q%7===0)].push(q);
}
const expect=[[11,13,17,19,23,29,31,37,41,43,47,53],
              [25,55,65,85,95,115,145],[49,77,91,119],[35,175,245]];
if(JSON.stringify(lists)!==JSON.stringify(expect))throw Error('cofactor lists');
console.log(lists);
```
