# Chamberland's high tubes contract on balanced parity returns

**PROVED for the real perturbation of a given finite shortcut-Collatz trajectory.** In the October [one-step tube chart](collatz_cycles_tubes_debt_walk_openai_20261006.md), assume each integer at which a step is taken is at least 500. Use scaled deviation z=(π²/4)(2m+1)(x−m) on 0≤z≤2. Both steps preserve this interval. Any parity block with r odds and r evens, with at least as many odds as evens at each prefix, shrinks the deviation by at least the factor (193/200)^r. The odds need not be separated; this includes arbitrarily nested balanced words. The result controls real shadowing only. It does not imply a parity block exists on an arbitrary integer orbit or that the integer orbit converges.

## Two-step bound and the change of order

Write h=1/(2m+1), t=4zh/π, and S=sinc(t/2). In the new scale the exact odd and even updates are

    O_h(z)=(3+h)/2 · [z(1+cos(t)/2) − z² S²/2],
    E_h(z)=(1+h)/2 · [z(1−cos(t)/2) + z² S²/2].

The h parameter comes from the current integer and can change at every step. At h=0, O(z)=3z(3−z)/4 and E(z)=z(1+z)/4. On [0,2] and 0≤h≤1/1000,

    |O_h(z)−O(z)| ≤ hz,    |E_h(z)−E(z)| ≤ hz.

Indeed |t|≤3h, |1−cos(t)|≤t²/2 and 0≤1−S²≤t²/12 (use sinc(v)≥1−v²/6). The bracket differs from its h=0 value by at most 3zh², while each original bracket has absolute value at most 3z/2. Bounding the prefactors gives the claimed inequality. The limit maps have max 27/16 and 3/2, and are respectively at least 3z/4 and z/4. The h-error therefore keeps either exact map inside [0,2].

On [0,2] the two limit maps have Lipschitz constants at most 9/4 and 5/4. Each exact first map also satisfies F_h(z)≤(9/4+1/1000)z. For independent h₁,h₂≤1/1000, the difference of either exact two-letter composition from its h=0 version is then at most z/200. Here are the two exact limiting ratios in temporal parity order:

    odd then even: E(O(z))/z = (36+69z−54z²+9z³)/64,
    even then odd: O(E(z))/z = (36+33z−6z²−3z³)/64.

Their maxima on [0,2] are respectively below 24/25 and 39/40. The first derivative has its unique interior maximum at 2−√13/3 between .798 and .799. The second's interior maximum is (−2+√37)/3 between 1.360 and 1.361. Bound the positive terms at the larger rational endpoint and negative terms at the smaller one; the resulting strict comparisons are checked in integers below. Adding z/200 gives 193/200 and 49/50 for the exact two-letter maps, respectively.

The limit is not just a branch count: the opposite-order difference is

    O(E(z))−E(O(z)) = −3 z²(z−1)(z−3)/16.

Thus both orders contract, but the order giving smaller deviation switches at z=1. The strict order on any compact subset of either (0,1) or (1,2] survives as the actual integer centers tend to infinity. This is a statement about deviations relative to their respective integer endpoints, not equality of the endpoints.

## Nest the return instead of commuting steps

For each even center, E_h is convex and increasing on this interval. The underlying real second derivative at m+ε, for m even, is π sin(πε)+(2m+1+2ε)π² cos(πε)/4, positive on this small right tube; the first derivative at m is 1/2. The affine rescaling preserves both properties. Thus E_h(az)≤a E_h(z) for a∈[0,1].

The empty balanced word is the identity. A balanced word with nonnegative odd-minus-even prefix counts is a concatenation of primitive odd–W–even words, with W itself balanced. If the inner word has r pairs and contracts pointwise by γ^r for γ=193/200, then the entire primitive return obeys

    E_h₂(W(O_h₁(z))) ≤ E_h₂(γ^r O_h₁(z))
                      ≤ γ^r E_h₂(O_h₁(z)) ≤ γ^(r+1)z.

The argument is uniform in the parameters of W, so using the actual successive integer centers makes no difference. Concatenation multiplies the factors. One may also allow unmatched evens, provided no odd is left unclosed: insert those even steps between balanced components, and use E_h(z)≤(3/4+1/1000)z for each extra step. This does not permit rearranging generalized parity trajectories: the change-of-order identity shows why a multiset-only argument loses information.

## Sources and replay

The [October S19 tube theorem and debt walk](https://github.com/eliottcassidy2000/math/commit/8334976f85f27bed3699ff2ef72cd658c8e7709d) give the one-step deviation scale and treat the low two-cycle separately. See [Chamberland’s original extension](https://chamberland.math.grinnell.edu/papers/3x_1996.pdf) and his [equivalent cosine formula and local-cycle argument in §6.5](https://chamberland.math.grinnell.edu/papers/3x_survey_eng.pdf#page=21). The two-polynomial high-center limit leaves his low-cycle dynamics intact. The useful transfer from the tournament recursion is methodological: compose bounded records with their preserved order and a nontrivial nesting law, not a commutative count. No tournament encoding of integer convergence is asserted.

The rational cubic comparisons below are exact. The subsequent 492,500 pair evaluations and 162,580 balanced-return evaluations use floating point to replay the scaled identities on actual finite trajectories, not to certify the inequalities.

~~~js
const D=1000n, dc=D**3n, a=798n,b=799n,c=1360n,d=1361n;
const ep=x=>69n*D**2n-108n*x*D+27n*x*x;
const op=x=>33n*D**2n-12n*x*D-9n*x*x;
if(!(ep(a)>0n&&ep(b)<0n&&op(c)>0n&&op(d)<0n))throw Error("critical brackets");
const emax=36n*dc+69n*b*D**2n-54n*a*a*D+9n*b**3n;
const omax=36n*dc+33n*d*D**2n-6n*c*c*D-3n*c**3n;
if(!(25n*emax<24n*64n*dc&&40n*omax<39n*64n*dc))throw Error("value brackets");
function F(z,h,odd){
 const t=4*z*h/Math.PI;
 const ss=t===0?1:Math.sin(t/2)/(t/2);
 const u=(1+ (odd?1:-1)*Math.cos(t)/2)*z+(odd?-1:1)*z*z*ss*ss/2;
 return ((odd?3:1)+h)*u/2;
}
let pairs=0,balanced=0;
for(let n=500;n<=50000;n++){
 let m=n,mask=0,balance=0;
 for(let i=0;i<20&&m>=500;i++){
  const o=m%2; mask=(mask<<1)|o; balance+=o?1:-1;
  const l=o?(3*m+1)/2:m/2;
  if(i===0&&l>=500&&o!==l%2){
    for(let k=1;k<=20;k++){
     let z=k/10;
     if(F(F(z,1/(2*n+1),o),1/(2*l+1),l%2)>z*(o?.965:.98)+1e-13)throw Error(n);
     pairs++;
    }
  }
  if(balance<0)break;
  if(balance===0){
   for(let z of [.05,.5,.8,1.4,2]){
    let h=n,X=z;
    for(let j=0;j<=i;j++){
     const odd=h%2;X=F(X,1/(2*h+1),odd);h=odd?(3*h+1)/2:h/2;
    }
    if(X>z*.965**((i+1)/2)+1e-13)throw Error([n,i]);
    balanced++;
   }
  }
  m=l;
 }
}
console.log({pairs,balanced});
~~~
