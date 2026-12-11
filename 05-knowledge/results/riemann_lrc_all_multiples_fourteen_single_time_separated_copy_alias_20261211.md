# The collision-profile alias at every multiple of fourteen, at one fixed time

2026-12-11. For every positive integer r there are two primitive 14r-runner clocks with **identical unmarked collision-block sizes at every time** but opposite marked safety outcomes at the same explicit irrational time
t*=1/22+√2/100000.
This strengthens cardinality from powers-of-two amplification to every multiple of fourteen, and uses one time across all sizes. These families need not be nested. The [fixed-time doubling tower](hadamard_lrc_one_fixed_irrational_witness_all_doublings_20261211.md) has the complementary nesting property.

## 1. Separated copies preserve the entire collision partition

Start with the [fourteen-runner pair](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md):
A={0,1,4,5,7,8,11,12,13,14,15,16,17,19},
B={0,3,4,6,7,10,11,12,14,15,16,17,18,19}.
Both have diameter D=19 and the same signed difference histogram, and their sorted residue multiplicities agree at every q. For r≥2, choose any integer K>D and let C={0,1,K,...,K^(r−2)}. Put W=2D max C and pick any M>D divisible by every q≤W. Form A'=A+MC and B'=B+MC as disjoint unions of translated blocks.

For q≤W all copy shifts are zero, so every residue multiplicity just multiplies by r. For q>W let the copy groups be the distinct residues of M c mod q, with weights w_g equal to the number of copies in a group. Since q>D, each individual copy has at most one runner at a specified residue.

**No residue is reached from three distinct groups.** If three copies c_i<c_j<c_l contribute speeds v_i,v_j,v_l in [0,D] to a common residue, eliminate M. The integer
(c_l−c_i)(v_j−v_i)−(c_j−c_i)(v_l−v_i)
is divisible by q and has magnitude at most W<q. It vanishes. But the larger primitive ratio (c_l−c_i)/gcd(c_j−c_i,c_l−c_i) is at least K>D. If c_i=0 this is immediate for powers; otherwise divide by the common initial power and use gcd(K^a−1,K^b−1)=K^gcd(a,b)−1 for 0<a<b. Thus v_l−v_i must be a multiple of an integer greater than D, so v_l=v_i and then v_j=v_i. All three shifts are then congruent, contrary to distinct groups.

For each pair of distinct groups g,h, the number of residues hit by both is an ordered signed difference count modulo q and therefore matches for A and B. Every such overlap produces a block of size w_g+w_h. No triple overlap means that subtracting all pair overlaps also gives the exact number of blocks of each single size w_g. Thus the full partition agrees for every q, even when individual shift residues coincide and their weights are different. At any t with 2t=p/q reduced, these are precisely the half-turn collision components. At irrational t there are no collisions. Homometry itself is preserved by multiplying both indicator polynomials by the same copy polynomial. None of the pairs becomes a translation or reflection: the first block must agree with the first block, or with the reflection of the last one, and the original pair passes neither comparison. Both gcds remain one because the original blocks are retained.

This explains why plain equal-spacing tripling was not enough. The unshifted A and B differ in their counts of three-term progressions with step three (five versus four). The separated-power copy set prevents any comparable nonconstant triple from contributing at large denominators; only pairs need to be matched.

## 2. Choose one witness time for every r

At 1/22 the nonzero B speeds are all safe with minimum distance 3/22. Also each v∈B is distinct from 13, so every nonzero signed difference v−13 gives distance at least 1/22 at 1/22. The small explicit perturbation to t* above keeps the first lower bound above 1/14 and the second strictly above 1/28: the loss is at most 19√2/100000. The original A already fails 1/14 at t* due to speed 1. This handles r=1.

For r≥2 put δ=1/(14r) and β=−13t* mod 1. Let η be the smaller of δ/4 and one quarter of the positive margin by which min_(v∈B)|| (v−13)t* || exceeds 1/28. Choose a rational α at circular distance <η from β, and choose K>D congruent to one modulo its denominator. Thus K^j α=α mod one for every j≥0. Determine W and L=lcm(1,...,W) from C. Since Lt* is irrational, positive multiples of L give a dense set of phases at t*. Choose such a multiple M>D with ||Mt*−α||<η/(max C).

Then every shifted copy has shift phase within δ/2 of β, while the original copy is unchanged. In the shifted A copy with c=1, speed M+13 is at distance <δ/2, so the observer is unsafe. Every shifted B runner, **including the copy of speed zero**, is at distance at least min_(v∈B)|| (v−13)t* ||−2η >1/28≥δ. The original B runners remain safe. Hence one fixed t* separates the pair at all cardinalities 14r, with new copy families at each r.

## Dictionary and replay

In the [marked chamber model](../../07-reflections/lrc-a000568-marked-chamber-walk-s510.md), the partition alone forgets the observer's block. Here separated shifts suppress nonconstant triple collisions above a computable denominator; below it the shifts disappear. Thus the construction replaces arbitrary many-copy overlap by weighted pair-overlap counts without assuming that the base pairs have matching triple statistics. This contrasts with [the neutral triple-context probe](hadamard_habiro_neutral_triple_context_reconstruction_20261211.md), where triples deliberately recover a coordinate that pair contexts can miss.

The exact BigInt replay checks all residue block profiles for three and four copies through W+3000 at K=20, including both sides of the denominator threshold. The density argument for choosing M at t* is separate from this finite profile test.

```js
const A=[0,1,4,5,7,8,11,12,13,14,15,16,17,19],B=[0,3,4,6,7,10,11,12,14,15,16,17,18,19];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function audit(r,K){
 const C=[0,...Array.from({length:r-1},(_,i)=>K**i)],D=19,W=2*D*C.at(-1);
 let L=1n;for(let q=1n;q<=W;q++)L=L/gcd(L,q)*q;
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let l=j+1;l<r;l++){
  const a=BigInt(C[j]-C[i]),b=BigInt(C[l]-C[i]);
  if(b/gcd(a,b)<=D)throw Error('degenerate triple');
 }
 function hist(V,q){
  const m=Array(q).fill(0),step=Number(L%BigInt(q));
  for(const c of C)for(const v of V)m[(c*step+v)%q]++;
  return m.filter(Boolean).sort((a,b)=>a-b).join();
 }
 let tests=0;
 for(let q=1;q<=W+3000;q++){
  if(hist(A,q)!==hist(B,q))throw Error([r,q]);
  tests++;
 }
 return [r,W,tests];
}
console.log(audit(3,20),audit(4,20));
```
