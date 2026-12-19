# The exceptional split primes have different norm-depth tails

The [generic split interpolation](https://github.com/eliottcassidy2000/math/blob/3924e46df38f6ce606618a282178f2133efb7f3b/research/hadamard-pollock-split-norm-depth-exact-interpolation.md) omits 7 and 19. Keep the same shared five indices at ratio 1:3, require p^d|Q, and let D_d denote the limiting paired target proportion (arbitrarily high output precision for each fixed d). Then at 7
```
D_0=1, D_1=141/343, D_∞=91/300,
D_d−D_∞=7^(-4 floor(d/2)) (D_(d mod 2)−D_∞).
```
At 19 put p=19, b=(p−1)/(3p), and write D_d=(1−1/p)U_d+V_d/p for unit and nonunit shared sums. For d≥1:
```
U_d = (p−1)/(2p) + p^(-d)
      + (p−1)/(2p) · sum_(1<=j<=floor((d−1)/2)) p^(-2j).
V_0=1, V_1=1/p,
V_d=(1−1/p)·13/p² + b/p² + p^(-4)V_(d−2)   (d≥2).
D_0=1, U_∞=19/40, V_∞=19/543, D_∞=4907/10860.
```
Thus the excess at 19 is **order 19^−d, with a parity-dependent coefficient**, rather than order 19^−2d as in the generic two-digit recursion. The leading coefficients of 19^−d are 189/380 for even d and 351/380 for odd d. These numbers also arise in separate finite output-precision counts; here they measure changing the allowed norm depth while output precision tends to infinity.

## Proof at 7

Use the source coordinate P_h(a)+aQ, P_h(a)=a(19a²−8ha+h²), where at either split prime Q ranges over the entire ideal p^d Z_p. When h is a unit, modulo 7 the cubic has one critical center a=h of multiplicity two for the derivative and the other image classes are regularly attained. Shift to the depressed cubic: at that class the linear coefficient has valuation exactly one. The subbranch therefore fills a complete depth-two cylinder at norm zero (after shifting a by the critical center modulo 7, divide the output change by 7² and the reduced map is linear with unit derivative). In particular d≥2 has no effect on this branch. When d=1 the center is a unit and the norm fills its whole depth-one cylinder. Thus its conditional masses are b+1/p² and b+1/p respectively.

For h divisible by p, the unit a branch is the same b cube-unit mass at every d≥1. With d=1 the nonunit a branch fills p²Z_p (take a=p; all outputs in that branch are divisible by p²). With d≥2 the nonunit branch is exactly the scaled d−2 problem after writing a=pa',h=ph',Q=p²Q'. It occupies mass p^−3 times the new image, disjoint from unit output. Average over h to get D_1 and the recurrence. The zero-norm fixed point is the known 91/300.

## Proof at 19

For unit h, P_h mod p is a quadratic with a unique critical class, attained at a unit. Every noncritical image class fills regularly. Lift the critical center α with P'_h(α)=0; P''_h(α)/2 is a unit. The critical branch deviations at norm zero are exactly a fixed unit times (p Z_p)², since the higher cubic term can be absorbed into a unit square by Hensel. Each center there remains a unit. Therefore allowing Q in p^dZ_p thickens this square image by that same ideal. This gives the displayed U_d, and a direct geometric sum gives its deviation from the limit:
```
U_d−U_∞ = p^(-d) − p/(2(p+1)) · p^(-2 ceil(d/2)).
```

For h nonunit and d=1, all outputs are in pZ_p and a unit center fills that ideal. For d≥2, split further:
- If v_p(h)=1, divide the unit-center output by p and write h=pH. Its reduction is a²(a−8H). Scaling by the unit H gives the 13-element image of u²(u−8) on nonzero u. Each image has a regular unit preimage: a nonzero critical center has a distinct nonzero simple companion, and zero is attained regularly at 8H. Thus these are full cylinders mod p², including the zero cylinder. The nonunit center branch is contained in that zero cylinder and adds nothing.
- If v_p(h)≥2, the unit-center branch divided by p gives the nonzero cube digits, with regular lifts and total mass b/p. The nonunit centers give a disjoint image scaled by p³ from the d−2 problem, with rescaled shared sum still nonunit.

Conditional on h nonunit these two cases have probabilities 1−1/p and 1/p, giving V_d. Solving the recurrence gives V_∞ and the stated overall limit. Its error is O(p^−2d), so the critical square branch supplies the leading O(p^−d) term.

## Small exact replay

This reproduces all d through output precision 7³ and 19². In each row the last array lists image sizes by increasing shared-sum valuation, using h=0 for the final entry. Multiplication by a unit changes no count for sums of the same valuation.

```js
const out=[];
for(const p of [7,19])for(let k=1;k<=(p===7?3:2);k++){
 const m=p**k;
 for(let d=0;d<=k;d++){
  const vals=[];
  for(let H=0;H<=k;H++){
   const h=p**H%m,seen=new Uint8Array(m);
   for(let a=0;a<m;a++){
    let q=p**d,x=a;while(q<m&&x%p===0){q*=p;x/=p;}
    const c=((a*(19*a*a-8*h*a+h*h))%q+q)%q;
    for(let z=c;z<m;z+=q)seen[z]=1;
   }
   vals.push(seen.reduce((a,b)=>a+b,0));
  }
  out.push(vals.join(","));
 }
}
if(out.join(";")!=="7,7;3,3;49,49,49;21,15,15;15,15,15;343,343,343,343;147,105,105,105;105,99,99,99;105,99,99,99;19,19;10,1;361,361,361;190,19,19;172,13,7")throw Error("prime scan");
```

These are exact local image measures for shared indices; they make no claim about an imposed global target height.
