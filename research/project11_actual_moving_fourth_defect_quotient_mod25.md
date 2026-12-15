# Quotients of moving actual fourth-face defects at precision 25

In the [actual shared-donor chart and pinned replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/501f2e27fc900f18feb3be54ecd210b6177cc7c7/notes/project11-actual-fourth-residual-second-digit.md), form the full unit quotient E(a,b)/E(a',b') in R=(Z/25)[Y]/(Y^5−Y−1). Do not replace E by a lifted shifted quadratic. The balanced coefficient decoder for one moving defect is [here](https://github.com/eliottcassidy2000/math/blob/0fb2561c114a6f846047a47d7584e33cf04cdbf5/research/project11_actual_fourth_defect_all_depth_two_scalar_decoder.md).

**The 15,625 ordered pairs give 2,605 quotients.** For b,b' distinct modulo 5, there are 2,500 quotients, each from exactly five pairs: the only ambiguity is simultaneous multiplication of both defects by 1+5h(Y+3), h in F5. For equal residues there are 100 quotients from 25 pairs each and five from 125 pairs each. Those last five are exactly 1+5h(Y+3), including 1.

## Proof by reduction and tangent planes

Let b=d+5k with d,k in {0,…,4}. The 25 defects at a fixed d form E_d times 1+5W_d. Here E_d=E(0,d), and W_d is the F5 span of u_d=(E(1,d)−E_d)/(5E_d) and v_d=(E(0,d+5)−E_d)/(5E_d). Division by 5 is performed before reduction, then division by the residue of E_d. The [pinned replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs) verifies the whole affine formula, through all 625 donor presentations. The coordinates below are in the order 1,Y,…,Y^4:

| d | u_d | v_d |
|---|---|---|
|0|3,1,0,0,0|4,2,4,3,2|
|1|3,3,0,1,2|0,2,0,1,2|
|2|3,3,0,1,3|0,3,0,4,2|
|3|4,3,1,3,3|4,3,4,2,2|
|4|3,1,2,0,2|0,0,2,0,2|

Every plane contains ℓ=(3,1,0,0,0): respectively it is u, u−v, u+v, u+v, u−v. Distinct planes meet exactly in that line, as the five classes of v in the quotient by ℓ are nonzero and pairwise nonproportional. The kernel of difference from W_d × W_e has size 5 for d≠e and 25 for d=e. This difference computes the multiplicative quotient exactly in the second digit because (5R)^2=0.

To separate the residue types, let Q_d=(Y+d+1)^2−1 over F5. A cross-product equality between two quotient words is an equality of polynomials, since its degree is at most four, below the field generator's degree five. The two roots of Q_d are −d and −d−2. Regard these as the edges of a 5-cycle on F5. For unequal edges, a reduced quotient with two roots left on each side identifies both original edges. A reduced quotient with one root on each side identifies an ordered path of length two in that cycle, and there is only one such path for the given endpoints. Neither case equals the identity. Thus all 20 ordered unequal-residue types are disjoint, each with 5^3 values and five pairs per value. At equal residues the union is the union of five planes through one common line, of size 5+5(25−5). A line point occurs in every plane and an off-line point in just one. This proves the multiplicities.

## Reduced test

After the published replay defines `entries`, `mul`, `V`, and `mod`, append the following to reproduce the planes. Verify each intersection by enumerating its 25 coordinates, or simply project along (3,1,0,0,0).
```js
function pow(a,n) {
  let z=V(1);
  for (;n;n>>=1,a=mul(a,a,5)) if(n&1)z=mul(z,a,5);
  return z;
}
for(let d=0;d<5;d++){
  let E=(a,b)=>entries.find(x=>x.a===a&&x.b===b).e;
  let D=E(0,d), inv=pow(D,3123); // 5^5−2
  let tangent=X=>mul(X.map((x,i)=>mod((x-D[i])/5,5)),inv,5);
  console.log(d,tangent(E(1,d)),tangent(E(0,d+5)));
}
```

The common multiplier fixes ratios but is observable on the individual fourth defects. Whether that simultaneous ambiguity lifts beyond precision 25 is a different question. Neither the quotient nor its ambiguity identifies a formal pivot in a Lean source.
