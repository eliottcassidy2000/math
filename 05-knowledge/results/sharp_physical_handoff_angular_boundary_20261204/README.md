# From the Hoffman–Singleton triangle to the degree-57 parameters by a sharp physical handoff

This complements the [leg-7 boundary](../leg7_micro_boundary_gaussian_divisors_20261204/README.md) and [Moore split projector](../moore_leg15_cube_gate_split_projector_20261204/README.md). The graph witness below is an induced forest, not a Moore graph. The accompanying angular results are about primitive right triangles and modular cubing.

## Sharp edit boundary for primitive Pythagorean component handoffs

Take three old tree components of sizes (a,b,c) forming a primitive Pythagorean triple, ordered as even leg, odd leg, hypotenuse. Retain the three component correspondences and require tree components on the other side. Read the new edge counts e_i. If their total and squared norm are the same as for the old vertex counts, and the edge counts are not a permutation of the old counts, at least three old vertices must be removed from some one component. The total vertex increase is exactly three because a tree has one fewer edge than vertices. Thus at least six additions and three deletions are necessary. A literal induced square-sum example attains these numbers.

Put h=e−(a,b,c). Then Σh=0 and <(a,b,c),h>=−‖h‖²/2. If no component loses more than two vertices net, then h_i≥−3 because the new vertex counts are e_i+1. Even if one permits additions within a component losing vertices, at most two old deletions there implies the same bound. In Euclid variables let x be the odd difference of the two parameters and y the smaller parameter. Then c−a=x²,c−b=2y², x odd, gcd(x,y)=1. For h=(u,v,−u−v) one needs
```
u x²+2v y²=u²+uv+v².
```
If u or v is zero, the unchanged coordinate leaves a pair with the same sum and squared sum, hence the same unordered pair. For nonzero u,v, the lower bounds on h leave 42 cases. The following residue certificate uses only x odd and gcd(x,y)=1. It reduces the cases to four.

```js
function gcd(a,b){return b ? gcd(b,a%b) : a;}
const mods=[8,9,7,13,16];
const counts=[0,0,0,0,0], survivors=[];
for(let u=-3;u<=6;u++){
  for(let v=-3;v<=6;v++){
    if(!u || !v || -u-v < -3) continue;
    const Q=u*u+u*v+v*v;
    const j=mods.findIndex(m =>
      !Array.from({length:m},(_,x)=>x).some(x => {
        if(m%2===0 && x%2===0) return false;
        return Array.from({length:m},(_,y)=>y).some(y =>
          gcd(gcd(x,y),m)===1 && (u*x*x+2*v*y*y-Q)%m===0);
      }));
    if(j<0) survivors.push([u,v,-u-v]);
    else counts[j]++;
  }
}
if(JSON.stringify(counts)!=="[31,4,1,1,1]" ||
   JSON.stringify(survivors)!=="[[-1,1,0],[-1,2,-1],[1,-1,0],[1,1,-2]]") throw Error("census");
```

The (−1,1,0) and (1,−1,0) survivors preserve the third coordinate and therefore only swap. The (−1,2,−1) survivor gives (2y−x)(2y+x)=3, forcing x=y=1. The (1,1,−2) survivor gives x²+2y²=3, again x=y=1. Both remaining moves permute (4,3,5).

For sharpness use old sizes (5,12,13) and new edges (7,8,15). Both total 30 and have squared sum 338. Actual new component sizes are (8,9,16). Use these three paths in the square-sum graph on their named labels:
```
[1,3,6,10,26,23,2,7]
[4,5,11,25,56,65,16,84,37,27,73,123]
[17,64,36,28,72,49,51,145,339,237,52,69,100,125,236,248]
```
Pairwise testing all 36 named vertices gives exactly the displayed path edges. The old board uses lengths (5,12,13). Remove entries (27,73,123) from the second path and append the last three entries of the first and third paths respectively. This yields (8,9,16) and its (7,8,15) edge readout, with six additions and three deletions. The lower bound is nine total edits. The modular argument proves at least three deletions, and this example is sharp. The maximum label 339 in the witness is not claimed minimal.

For the user's geometry comparison, full Pythagorean closure would force a permutation even with unrestricted edits, provided both total and squared norm are preserved. For a right triple the squared norm is twice the hypotenuse squared. Hence the hypotenuse is unchanged and the two leg lengths are determined up to order by their sum and squared sum. The sharp witness really changes the shape only because the output (7,8,15) is not a right triple. It has an exact close to the Moore branch:
```
7+8=15, 7·8=56, 7²+8²=113, 15²−113=112, 113²−112²=15².
```
This follows generally from expanding the sum of consecutive sides; it does not construct the degree-57 Moore graph. The original geometry-preserving swap/rotation comparison is in [the handoff note](https://github.com/eliottcassidy2000/math/commit/7d43e4c7bb5644178a4364c6a94a70bcf9636988).

### The handoff is unique at these two moments

If an integer triple sums to 30 and has squared sum 338, subtract 10 from each coordinate. The deviations sum to zero and their squares sum to 38. The maximum deviation z is between 1 and 5, since the other two squares sum to at least z²/2. Their squared difference is 76−3z². At z=1,2,3,4,5 these are 73,64,49,28,1. The option z=2 gives another deviation 3, contradicting maximality; z=3 and 5 give exactly the original and the new count triples, up to permutation. The sole component assignment of the new vertex sizes (8,9,16) to the old (5,12,13) that removes only three vertices is the displayed assignment. More generally a handoff to consecutive edge counts r,r+1 plus their sum t=2r+1 requires old perimeter 2t and old hypotenuse c with (2c)²−3t²=1. Of the nontrivial Moore leg candidates 3,5,15, only 15 satisfies this Pell condition, with c=13.

## Universal coordinate-cube moduli after a geometric power

For m≥1, form the primitive triangle (a_m,b_m,c_m) by taking the m-th Gaussian power of a+ib, with a the odd leg and b the even leg of a primitive Pythagorean input. Absolute values and leg order are irrelevant to the defect. Then c_m=c^m. Define D(m) as the gcd, over all primitive inputs, of the coordinate-cubing defect 3(a_m b_m c_m)². The exact formula is

D(m) = 2^(4+2v₂(m)) · Π p^(2+2v_p(m)+[p=3]),

where the product is over odd primes p satisfying p−(−1/p) | 4m, and (−1/p) is the Legendre symbol. This determines the least power forcing any finite target modulus M: take the least common multiple of the prime-power valuation requirements below and the order conditions p−(−1/p) | 4m for odd p|M.

Primitivity. Reduction of a+ib mod an odd p is nonzero, since a,b are coprime. In F_p[i], a field or product of two fields, a nonzero element cannot have zero power. At 2, the reduction is 1 or i, so real and imaginary components always have opposite parity. Thus no prime divides both output legs, and the hypotenuse is exactly c^m. The initial identity a⁶+b⁶−c⁶=−3(abc)² then applies.

At 2, an odd exponent k preserves the valuation of the even Gaussian coordinate. The imaginary expansion begins with k a^(k−1)b and all later imaginary terms contain b³. Squaring adds exactly one to that valuation, since a is odd, and the real coordinate stays odd. Thus the least possible valuation of the new even leg is 2+v₂(m), attained by input (3,4,5).

At an odd prime p, first assume p∤c. Put z=(a+ib)/c in the unramified quadratic algebra, split or inert as appropriate. In the split case the valuation of an element is the minimum of its two component valuations. The norm-one group modulo p is cyclic of order L=p−(−1/p). When p splits use (u,u⁻¹) in F_p×F_p; when p is inert use the kernel of the finite field norm. Exact identity
```
z^(4m)−1 = 4i·(a_m b_m/c_m²)·z^(2m)
```
shows that the p-adic valuation on its left is v_p(a_m b_m). Therefore L|4m makes it at least 1+v_p(m) by raising z^L from 1 mod p, using the ordinary odd-prime binomial lifting rule in each component. If L∤4m the generator gives valuation zero.

To see sharpness, realize a norm-one generator by a Cayley parameter z=(1+it)/(1−it) modulo p. All nonexceptional z≠−1 occur by the inverse Cayley formula, so a generator occurs since L≥4. Lift t modulo p². The derivative of z(t)^L is a unit since p∤2L and its denominator is a unit. Exactly one of the p lifts has z^L=1 mod p². This can also be seen in the norm-one tangent, of order p, as the first derivative is injective on the p possible parameter changes. Take any other lift. Realize it by coprime Euclid parameters: take even n in the chosen t class modulo p², and odd u=1+2p²n, so n/u≡t and u>n. Then the normalized triangle is (u+in)/(u−in), exactly of the requisite type. If L|4m this witness attains valuation 1+v_p(m). If L∤4m any lift of the generator attains zero, and then p is absent from D(m) except for the intrinsic scalar 3 (p=3 already qualifies).

In the remaining case p|c, p necessarily splits. The primitive powered legs are units at p, and the hypotenuse contributes m v_p(c)≥m≥1+v_p(m), so such inputs do not reduce the gcd. This completes the formula.

One way to state the least-power inverse is to require, for every odd p|M, a multiple of L/gcd(4,L) and of p^max(0,ceil((v_p(M)−2−[p=3])/2)). At 2 require 2^max(0,ceil((v₂(M)−4)/2)). The least common multiple is both necessary and sufficient.

Examples. D(1)=10800. D(2)=2116800=196·10800, universal after one angle doubling. It contains 30240, and the least forced angular power for 30240 is two. Odd angular powers leave the individual 30240 pass/fail gate unchanged: they leave the valuation at 2 unchanged and act invertibly on the order-eight circle modulo 7. D(3)=1987642800=429²·10800, adding squared factors at 11 and 13 and an extra square of 3. This explains simultaneously why the parent saw geometric cubing collapse both modular circles to axis points. Independent exact BigInt gcd replay over 178 primitive triples (Euclid's larger parameter through 29) reproduced the full formula for all m=1,...,24.

Sources [parent's coordinate and geometric cube comparison](https://github.com/eliottcassidy2000/math/commit/7b35412ffd3992e0dfa7c24e5c33782429bfbd89), [30240 gate](https://github.com/eliottcassidy2000/math/commit/068e962b314429875404e70f5c897e95100e3889), [finite-field circle background](https://www.math.utah.edu/~howe/2022-spring/4400/savin.pdf#page=99).

## 3. The one higher angular root and how to prescribe a divisor core

[Cohn's lemma in Perfect Pell Powers](https://www.cambridge.org/core/journals/glasgow-mathematical-journal/article/perfect-pell-powers/FC63F15647E84273C77B910D003C0192), building on Ljunggren, says that the sole nontrivial positive solution of t²+1=2y^k with k>2 is (t,y,k)=(239,13,4). Since angular powering preserves primitivity and raises the hypotenuse to the k-th power, the only possible angular handoff of order greater than two into the consecutive-hypotenuse branch is this fourth power. It is realized by (5,12,13) → (119,120,169) → (239,28560,28561), applying the double-angle side formula twice. A square hypotenuse h² on the branch has the consecutive-leg parent ((t−1)/2,(t+1)/2,h), since its legs have squares summing to (t²+1)/2=h² and their double-angle outputs are t and (t²−1)/2. Conversely any such parent must have consecutive legs, so it is unique up to ordering.

The repeated-prime divisor lane extends beyond one finite p²qr witness in this precise sense. Fix any core P=product of p_i^e_i with e_i≥1 and distinct p_i=1 mod 4. Lift a square root of −1 at each prime so that v_p_i(t0²+1)=e_i exactly; a simple root has one lift that continues to the next power and the other lifts stop at this valuation. Choose t0 odd by CRT and take M=2 product p_i^(e_i+1). Then every t=t0+Mj has the prescribed valuations, and G(j)=((t0+Mj)²+1)/(2P) is an integer polynomial. Its discriminant is negative, its leading coefficient is positive and supported only at 2 and the given primes, and the constant term is a unit at each such prime (including 2). At every other prime the leading coefficient is a unit and the degree is two in an odd field, so no prime divides all its values. By [Lemke Oliver, Theorem 1](https://lemkeoliver.github.io/papers/04-Quadratic.pdf), infinitely many values of G are squarefree with at most two prime factors. As G grows and has none of the prescribed primes, this gives infinitely many branch hypotenuses with any given split-prime core and one or two new distinct primes. In particular it gives infinitely many of the union p²q or p²qr for each fixed split p, but does not assert either individual lane is infinite. For p=5 one choice is t0=7 and M=250, giving G=1250j²+70j+1.

The two rigorous global boundaries remain different: no higher angular root other than the explicit fourth power, and no missing-Moore conclusion from equal moments or a square-sum edit.
