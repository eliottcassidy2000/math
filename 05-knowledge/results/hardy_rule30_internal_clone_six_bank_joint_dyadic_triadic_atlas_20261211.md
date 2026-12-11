# The all-odd Rule 30 clone bank has an exact 2–3 compatibility table

**Proved for Ramanujan’s six fixed marks and arbitrarily late clone widths.** [Ramanujan’s internal-mark bank](ramanujan_rule30_all_odd_collatz_cylinders_internal_clone_bank_20261211.md) attains every odd class at every 2-adic precision. A simultaneous 3-adic read is much more restrictive. For B≥5, E≥2 and m≥max(B,E), **exactly 5/16 of the odd-dyadic × all-triadic cells** modulo (2^B,3^E) are attained. The fraction is constant with depth. This is for these six families, not a classification of all internal marks up to order 11.

[Ramanujan's independent three-prime atlas](ramanujan_rule30_internal_clone_joint_235_atlas_20261211.md) and [Weil's three-prime lift](../../research/rule30-internal-clone-six-mark-joint-235-atlas.md) refine these families at 5. The two-prime result here isolates the ten surviving rectangles after projection and gives a separate exact coverage fraction and replay.

The surprising failure of a naïve CRT step is that exponent parity is shared. For example a 3-adic output divisible by 3 requires the dyadic count to be **1 mod 16**. The dyadic atlas alone does not detect this.

## Full table for the six families

The notation a/q means the full congruence class a mod q. Each lane has the listed joint Cartesian image. Reduce at the requested levels; the odd/even lane labels refer to clone width m. A square means any square of Z₃.

| Mark (N,v) | even: dyadic | even: triadic | odd: dyadic | odd: triadic |
|---|---|---|---|---|
| (7,3) | 13/16 | 1/3 | 1/16 | 0/3 |
| (8,4) | 31/32 | 1/3 | 7/32 | 2/3 |
| (9,3) | 9/16 | 2/3 | 5/16 | 1/3 |
| (10,4) | 15/16 | C + 3132·(squares) | 11/16 | 2/9 |
| (10,5) | 3/16 | 1/3 | 15/16 | 2/3 |
| (11,1) | 31/32 | 14/27 | 23/32 | 2/9 |

Here C=−7−3·109²/464∈Z₃ with C≡14 mod27. Both narrow lanes in the triadic class 14 mod27 (the folded even (10,4) lane and regular even (11,1)) are completely contained in the odd (10,5) rectangle. Removing these two **lanes**, not their entire families, leaves ten disjoint rectangles. They total 45 of 144 pairs on the base board of 16 odd classes mod32 and 9 classes mod9. Each lifts fully. The only overlap in their dyadic projections is at 31 mod32, where their triadic classes are disjoint. Any bank of order≤11 which realizes this full joint set must still use at least six families, by projecting to Ramanujan’s dyadic lower bound. This does not rule out banks with a strictly larger joint image.

## Derivation from the literal clone coefficients

I reran Ramanujan’s subset DP, including his 66 families and 24 literal clone checks. The coefficients A_j indexed by j=1,2,… in H(m)=Σ A_j j^m are:
```
 (7,3)   −13,    8,   10
 (8,4)   −21,   16,   20
 (9,3)  −117,  −70,  206
 (10,4)   −7, −327,  358,  348
 (10,5)  −51, −281,  374,  324
 (11,1)  −13, −594, 1020, 1920, 240
```
The dyadic lanes are Ramanujan’s exact isometries. They give, for each target, a congruence in x=(m−ε)/2 modulo a power of 2, with fixed parity ε. For the triadic reading discard the 3^m term for m≥E. Then y=2^m ranges through either y≡1 mod3 or y≡−1 mod3, isometrically parametrized by x modulo each power of 3 after the first digit. The first three remaining polynomials are affine units in y. For (10,5) the derivative of −51−281y+324y² is a unit on either branch, and the difference quotient is a unit throughout; this gives the 1/3 and 2/3 lanes.

For (10,4),
```
 H = −7 + 3(116y²−109y) = C + 348(y−109/232)² .
```
The center y=109/232 lies in 1+3Z₃. The even branch is exactly the square image with scale 348·9=3132. In the odd branch, 116(y+y′)−109 is a unit, so the quadratic inside parentheses maps the branch isometrically onto 0 mod3, giving 2 mod9 for H.

For (11,1), write the stabilized phase function
```
  fε(x) = −13−594·2^ε·4^x + 1920·4^ε·16^x + 240·5^ε·25^x,
               x=(m−ε)/2 .
```
Use exp(x log u) for u=4,16,25 in Z₃. All three coefficients have a factor 3. For ε=1 all terms of degree k≥2 are divisible by 27, because k+1−v₃(k!)≥3; the first difference f₁(1)−f₁(0) is 9 mod27. Thus the series normalized by subtracting its constant and dividing by 9 has unit linear coefficient and all other coefficients divisible by 3. For ε=0, the leading contributions of degrees 2 and 3 cancel mod81: 1920/3≡1, 240/3≡2, and log16/3≡log25/3≡2 mod3, while the 4^x term has coefficient divisible by 27. Terms k≥4 already satisfy k+1−v₃(k!)≥4. Now f₀(1)−f₀(0)≡−27 mod81, so normalizing by 27 gives a unit linear coefficient. In each case the normalized series is a bijective isometry by its unit difference quotient. f₁(0)≡2 mod9 and f₀(0)≡14 mod27, proving the final row.

Each triadic target is achievable by fixing x modulo some power of 3. Combine that restriction with the independent 2-primary congruence in x for a chosen dyadic address. CRT gives arbitrarily large positive m. A dyadic and a triadic target cannot use *different* width parities of the same family. The earlier [two newest-ear 2–3–5 theorem](hardy_rule30_ear_joint_235_cylinders_and_5adic_folds_20261211.md) illustrates the same distinction and gives an independent square-fold model at the next odd prime.

## Exact modular replay

2,439,576 raw modular evaluations over 35 precision windows (B=5,…,9; E=2,…,8). Each stabilized exponential array is evaluated by modular recurrence, and the actual union is checked against all ten rectangles and their exact cardinality. The run interval is an entire joint exponent period or a multiple: for the odd bases in the dyadic read at these families, the unit orders divide 2^(B−2) and the nonconstant coefficients are even, so period 2^(B−3) suffices. In the triadic read the unit orders divide 2·3^(E−1). This is a statement about finite parity readouts of sparse Hamilton-path heights, not unrestricted integer or Collatz stopping-time coverage.

```js
const A=[[0,-13,8,10],[0,-21,16,20],[0,-117,-70,206],[0,-7,-327,358,348],[0,-51,-281,374,324],[0,-13,-594,1020,1920,240]];
const cases=[[13,16,1,3],[1,16,0,3],[31,32,1,3],[7,32,2,3],[9,16,2,3],[5,16,1,3],[11,16,2,9],[3,16,1,3],[15,16,2,3],[23,32,2,9]];
const norm=(v,q)=>(v%q+q)%q;
const pw=(a,n,q)=>{let r=1;for(let i=0;i<n;i++)r=r*a%q;return r;};
let tests=0,windows=0;
for(let B=5;B<=9;B++)for(let E=2;E<=8;E++){
 const U=2**B,V=3**E,N=2**(B-3)*3**(E-1),start=Math.max(B,E);
 const seen=new Set();
 for(const t of A){
  const X=t.map((_,j)=>pw(j,start,U)),Y=t.map((_,j)=>pw(j,start,V));
  for(let k=0;k<N;k++){
   let a=0,b=0;for(let j=1;j<t.length;j++){a+=t[j]*X[j];b+=t[j]*Y[j];X[j]=X[j]*j%U;Y[j]=Y[j]*j%V;}
   a=norm(a,U);b=norm(b,V);if(!cases.some(([r,q,h,p])=>a%q===r&&b%p===h))throw Error('unexpected cell');
   seen.add(a*V+b);tests++;
  }
 }
 if(seen.size!==45*2**(B-5)*3**(E-2))throw Error('missing cells');
 windows++;
}
console.log({tests,windows});
```

## All 66 marked choices: a finite surviving obstruction

For comparison, ranging over **all** marked families of seed orders 1,…,11 gives 32, 92, 266, and 792 cells in the boards (mod32) × (mod 3^E) for E=1,2,3,4, respectively (out of 48, 144, 432, and 1296). In particular, even the larger 66-family menu cannot pair a count of 23 mod32 with 0 or 1 mod3. At E=1 the missing triadic entries, in ascending odd dyadic order from 1 to 31, are:
```
   –, 0, 02, 01, –, 01, 0, 01, –, 0, –, 01, –, 1, 0, 0.
```
This is a finite base-board statement, not an infinite-depth fraction for the 66. To replay from Ramanujan’s `forms` (including the eleven source marks), for each family and every m in [max(5,E), max(5,E)+8·3^(E−1)), insert the pair of residues of its full exponential formula. The nonunits have died and the interval contains every unit exponent phase for both moduli. Compare the union cardinality with the four values above.
