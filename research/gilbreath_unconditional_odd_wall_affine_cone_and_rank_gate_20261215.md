# The Gilbreath affine sign cone does not need a wall-one premise

**Proved:** the two-parameter deformation preserves all comparison signs for any integer tape starting with 2,3,5,7,11 and having only odd labels thereafter, even if its wall already fails. It also gives a finite exact rank test for when there are *no other* real deformations. No claim is made that the rank test holds at all depths or that the next prime wall is one.

## Parity replaces the unit-wall hypothesis

Write the gap row as (1,2,2,4,g₄,…), with every tail gap positive and even. Fix the first two labels 2,3. For b>1 and 2λ>b−1 replace every gap after the initial 1 by

    g' = b + λ(g−2).

The restriction implies λ>0. The signs of comparisons in the top input row remain positive. Between two tail gaps the shift cancels, and beginning at difference-row 2 all off-wall values are simply multiplied by λ. The comparison between the first gap 1 and the next gap remains positive and starts the wall in row 2 at W'₂=b−1, while W₂=1.

From that point let W be the original wall value and E its adjacent right driver. W is odd and E is even: the parity follows at every fold, whether or not W equals 1. In particular |W−E|≥1. Put e=b−1−λ and η₂=1. At each step use

    W' = λW + ηe,       E' = λE,       η_next = η sign(W−E).

This is exact by induction, because |e|<λ and therefore λ(W−E)+ηe has precisely the sign of W−E. Taking the absolute value gives the next formula. No wall tie is possible. Thus all strict signs *and* all off-wall ties agree on the whole tape, finite or infinite. The deformed wall really is a two-branch law, but the two branches are offsets of a generally varying λW, not two absolute heights unless W is constant.

The odd-height code has an exact threshold: W=1 iff 0<W'<2λ, and W is recovered as the nearest odd integer to W'/λ. This is only a read given an exact deformed wall height, not a bound on that height.

## The cone and exact finite rank criterion

In the deformed top row the labels at the 5 and 11 addresses are x=3+b and y=3+3b+2λ. The inequalities become x>4 and y>4x−10, as in [the checked two-mark cone](https://github.com/eliottcassidy2000/math/blob/2a7969d69b4dfe7e0ca196605ee1f1393cd1f7f2/research/heraclitus_gilbreath_actual_prime_full_sign_excess_gap_ray_20261215.md). The early strict comparisons at depths 2 and 4 require precisely those inequalities for that affine family. The formula for label n≥1 is

    3 + (n−1)(x−3) + ((p_n−3)/2−(n−1))(y−3x+6),

where p_n denotes the *reference* label (prime in the prime application). The extra premise that each original wall entry is 1 in the earlier two-state argument is unnecessary for either the cone inclusion or its completeness under the following rank condition.

On a finite chart ending at index N≥4, substitute its fixed comparison signs into the difference recurrence, with zero output at a specified tie. Each tied raw comparison is then a homogeneous linear equation on input *perturbations*; each strict comparison is an open affine inequality. These conditions are equivalent to the given sign chart by direct induction, including at ties. Keep the first two labels fixed, so there are N−1 perturbation coordinates. The space of tie solutions contains the two affine deformation directions parametrized by x,y. The full finite real sign fiber is exactly the displayed two-parameter cone **iff the tie rows have rank N−3**. Indeed full rank in this sense leaves just our plane; deficient rank supplies a nonplane perturbation of arbitrarily small size, since all finitely many strict comparisons have positive slack at the reference tape. The known sequential unit pivots certify this rank when every post-seed endpoint has a tie. The rank condition also allows an untied endpoint to be eliminated retroactively by additional ties involving later labels.

For an infinite tape, an exact sufficient algebraic test is that, after resetting the perturbations at the two addresses 5 and 11 to zero, every coordinate functional is a finite linear combination of tie rows and anchor equations. No convergence assumption enters, since every row and every such certificate has finite support. This is not a claimed equivalence for infinitely many strict inequalities, which may accumulate. If this sufficient test could be verified on the actual infinite prime tape, the classification plus [rational prime-tape rigidity](https://github.com/eliottcassidy2000/math/blob/1febda5cc57c9b73401623b5a93782558bf309f4/research/ramanujan_gilbreath_rational_prime_tape_bounded_omega_rigidity_20261215.md) would eliminate any other increasing infinite prime-labelled tape with the same signs and first two labels, even if missing terminal ties are repaired off their own edges. This is uniqueness of a supplied sign chart, not the assertion that its wall stays 1.

### A later edge can repair a skipped pivot

On the reference labels (2,3,5,7,11,21,31), the edge ending at 21 has **no tie**: its diagonal below the label is (10,6,4,2,1). Yet with the seed fixed the two final labels are uniquely determined by the full later chart. Write their two gaps h,k. The gap comparison in the next column ties, fixing k=h. The following rows of the resulting chart, in the chamber of the reference signs, are (1,0,2,h−4,0), then (1,2,h−6,h−4), then (1,h−8,2). The final comparison of the last two cells in that row is a tie: h−8=2. Thus h=k=10. This supplies an actual rank repair, not just a relaxation of the hypotheses. The tape is synthetic.

## Hostiles and source connection

- For any integer modulus M≥1 take b=2 and λ=1+M. The transformed gaps and labels have the same residues; equal signs then give the same full residue triangle. The wall through label 11 changes from 1 to 1+2M. This works on **every finite or infinite extension of the actual prime tape**, without any assumption about its future wall, but the transformed tape is generally not prime-labelled. It shows that the complete sign chart plus any fixed finite modular bank does not by itself certify the wall in the class of odd-labelled tapes.
- Base gap tape (1,2,2,4,2,10) comes from (2,3,5,7,11,13,23) and already fails at the last wall height 3. With b=2 and λ=3 its gap tape becomes (1,2,2,8,2,26); wall (1,1,1,1,1,3) becomes (1,1,1,5,1,11), with identical comparison signs. The base skips primes, so this is not a genuine counterexample. At the parameter boundary b−1=2λ the strict fourth-depth comparison becomes a tie on the true prefix ending in 11. At b=1 the strict depth-two comparison becomes a tie.
- The [odd-color cover atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) asks for owner, phase and magnitude separately. Here parity is enough to pay the minimum slack on the wall but not its height; the orientation product η is the missing signed phase for changing the amplitude. The [near-dyadic parity screen](https://github.com/eliottcassidy2000/math/blob/291446cece953f42497919851aef53f3794936ad/research/gilbreath-known-wall-parity-sharp-pascal-defect.md) uses a *known* unit wall and produces a different bound. The [fixed-base Witt logarithmic jet](https://github.com/eliottcassidy2000/math/blob/978024364bec051ec2313bcecb223378650d587d/research/witt-short-teichmueller-translation-stable-logarithmic-jet.md) similarly separates a given coherent transformation from arithmetic selection of a common input. The two operations are not identified.

## Finite replay

Run as JavaScript. It checks 3,906 reference gap tapes, seven affine parameters each, verifying the entire sign board and wall transport. The largest sampled base wall height is 5.

~~~js
function chart(g) {
  let v=g.slice(), w=[], s=[];
  while (v.length) {
    w.push(v[0]); s.push(v.slice(1).map((x,j)=>Math.sign(x-v[j])));
    v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
  }
  return [w,s];
}
let checks=0, maxWall=0;
const ds=[2,4,6,8,10];
for(let n=0;n<=5;n++) for(let c=0;c<5**n;c++){
  const g=[1,2,2,4,...Array.from({length:n},(_,j)=>ds[Math.floor(c/5**j)%5])];
  const [w,s]=chart(g);
  for(const [b,lam] of [[2,3],[4,2],[6,3],[8,4],[3,2],[2,7],[12,9]]){
    const [v,t]=chart(g.map((x,j)=>j?b+lam*(x-2):x));
    if(JSON.stringify(s)!==JSON.stringify(t))throw Error('sign');
    let eta=1;
    for(let j=1;j<g.length;j++){
      if(v[j]!==lam*w[j]+eta*(b-1-lam))throw Error('height');
      eta*=-s[j][0]; // chart sign was right minus left
    }
    checks++;
  }
  maxWall=Math.max(maxWall,...w);
}
console.log(checks,maxWall); // 27342, 5
~~~
