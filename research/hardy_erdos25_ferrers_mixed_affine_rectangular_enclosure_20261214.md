# Erdős #25: nested mixed anchors admit a finite rectangle enclosure

The [rational-anchor phase screens](https://github.com/eliottcassidy2000/abstract-structures/blob/94aa972db8e18a91c6dba5b41df6a25763885653/abstract-concepts/erdos25-rational-anchor-phase-screens.md) retain essentially one common affine anchor per surviving chart. This result allows each modulus to mix **two** different affine anchors. Unlike the [summable joint gates](https://github.com/eliottcassidy2000/math/blob/54470e6e538721d7307c7307c975eee7e35b34d7/05-knowledge/results/erdos25_mixed_prime_projection_gates_20261210.md), it does not assign a summable charge to individual tail rules.

**Statement.** Fix rational anchors alpha,beta with positive denominators, and disjoint sets of permitted left and right primes. Left moduli d use only left primes coprime to denominator(alpha); right moduli e use only right primes coprime to denominator(beta). On each allowed pair (d,e), take the singleton CRT class n≡alpha mod d, n≡beta mod e, activated at n≥de as in [Erdős #25](https://www.erdosproblems.com/25). Assume the sets N(e) of allowed left moduli for each right modulus e are totally ordered by inclusion (the Ferrers, or nested-neighborhood, condition). Then the activated union has logarithmic density equal to its unactivated Haar mass. The same holds for a finite union of such systems, even with different anchors or prime partitions, provided the physical singleton rules obey the original bookkeeping. No answer for arbitrary mixed pairs is claimed.

**Affine rectangle input.** For any one side and any set of its moduli, the unactivated union of its congruences is the affine pullback of a union of multiples. The cited phase-screen lemma gives finite inside approximations by periodic sets with arbitrarily small limiting harmonic and Haar error. For one rectangle (one such left union intersected with one right union), replacing both sides by their finite approximants changes the rectangle by a subset of the union of the two tails. Hence any finite union of these rectangles has logarithmic density equal to Haar, even if its rectangles come from several systems. This step alone does not say that the input relation is a finite rectangle union.

**Nested-neighborhood enclosure.** Let A_e be the left union from N(e), B_e the right class, and U=∪_e (A_e×B_e) in the left/right profinite product. Fix an integer K≥1 and bin the A_e by their Haar masses in intervals of width 1/K: use the disjoint half-open bins, putting mass 1 in the final bin. In each bin j replace every A_e by V_j, the union of the A_e in that bin. The sets are nested, so μ(V_j)=sup_(e in bin j) μ(A_e); this holds for countable chains by finite-union equivalence to some member. Let C_j be the union of the B_e in the bin. Then
```
U ⊆ U_K = union_(j) (V_j × C_j).
```
This is a union of at most K affine rectangles. Condition on an arbitrary right-coordinate point. If no B_e holds, both left sections are empty. Otherwise choose the highest bin containing an active B_e and any one active e in that bin. The left section of the outer enclosure is V_j, because lower-bin left choices are subsets of every left choice in this higher bin. The original left section contains A_e. The conditional left mass added is therefore at most 1/K, regardless of how many right moduli fired. Left and right coordinates are independent under Haar because the prime sets are disjoint. Integrating gives μ(U_K\U)≤1/K.

Every activated hit lies in U_K on the integers, so its upper logarithmic density is at most μ(U)+1/K by the rectangle input. Every finite prefix of physical rules is periodic after a bounded initial segment; its logarithmic density is its Haar mass. Monotone convergence over prefixes gives the lower bound μ(U). Let K→∞. For a finite union of systems, enclose separately and use the sum of the arbitrarily small errors. Activation is never lowered in the lower bound.

**An infinite, nonrectangular example.** Choose a sparse sequence of left primes p_i>3 with finite positive reciprocal sum, and finite disjoint blocks Q_j of right primes, all disjoint from the p_i and larger than 3. For each q∈Q_j allow exactly the left primes p_i with i≥j. Use anchors 1/2 and 2/3. Require Σ_(q∈Q_j)1/q≥1/(Σ_(i≥j)1/p_i), possible by divergence of the available prime reciprocals. Then Σ_(allowed pairs)1/(p_iq)=∞, but the activated union has density
```
Σ_(j≥1) [∏_(l<j)∏_(q∈Q_l)(1−1/q)] ·
         [1−∏_(q∈Q_j)(1−1/q)] ·
         [1−∏_(i≥j)(1−1/p_i)].
```
This follows by conditioning on the first active right block. The density is strictly between zero and one. The rows really use both rational anchors; the conclusion here does not require summing individual modulus costs or treating the relation as a single full rectangle.

**Check.** Enumerate the exact period 255,255 for both rational anchors on 64 small nested boards and four values of K. All 256 containments and Haar error inequalities agree with the proof.
```js
const P=[3,5,7],Q=[11,13,17],M=[...P,...Q].reduce((a,b)=>a*b,1);
let seed=12345, boards=0,tests=0;
function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n;}
const ab=Array.from({length:M},(_,i)=>[
 P.reduce((b,p,j)=>b+( (2*i-1)%p===0 ?1<<j:0),0),
 Q.reduce((b,q,j)=>b+( (3*i-2)%q===0 ?1<<j:0),0)
]);
const F=Array.from({length:8},(_,m)=>ab.filter(([x])=>x&m).length);
for(let trial=0;trial<64;trial++){
 let perm=[0,1,2].sort((a,b)=>a-b);
 for(let n=2;n>0;n--){let k=rng(n+1);[perm[n],perm[k]]=[perm[k],perm[n]];}
 let neighbors=Q.map(()=>perm.slice(0,rng(4)).reduce((b,j)=>b|1<<j,0));
 for(let K of [2,3,4,8]){
  let bins=neighbors.map(m=>Math.min(K-1,Math.floor(K*F[m]/M)));
  let top=Array(K).fill(0);neighbors.forEach((m,i)=>{top[bins[i]]|=m;});
  let extra=0;
  for(const [x,y] of ab){
   let actual=neighbors.some((m,j)=>(x&m)&&(y&(1<<j)));
   let upper=neighbors.some((m,j)=>(x&top[bins[j]])&&(y&(1<<j)));
   if(actual&&!upper)throw Error("coverage");
   extra+=Number(upper&&!actual);
  }
  if(K*extra>M)throw Error("Haar budget");tests++;
 }
 boards++;
}
console.log({boards,tests,period:M});
```
