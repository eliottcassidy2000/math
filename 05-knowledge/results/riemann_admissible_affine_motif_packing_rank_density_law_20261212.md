# Rank density determines the logarithmic cost of admissible motif packing

2026-12-12. The hidden Gilbreath switch has three parameters (start, midpoint, asymmetry), but the four guard sites have rank only two. This is an instance of a general packing law: the exponent is the largest site-count-to-rank ratio of **any marked submotif**, not necessarily that of the full motif. In particular the four guards alone force the logarithm-squared lower bound, even if only one of the switch assignments is admissible.

## Statement

Fix distinct integer affine site forms

    F_j(x,t) = x + a_j · t + c_j,   j=1,...,b,

with t in Z^d, and write v_j=(1,a_j) for their homogeneous coefficient rows. Repeated homogeneous rows are permitted if the affine forms are distinct. For each nonempty index set I let r(I)=rank_Q{v_j:j∈I}, and define

    gamma = max_(I≠empty) |I|/r(I).

Assume the family has no fixed local obstruction: for every prime p<=b, some shape vector t modulo p has the set of F_j(0,t) missing a residue. This is necessary for even one admissible motif, and the chosen parameters at these finitely many primes can be combined by CRT. A motif means a specialization where its b sites are distinct. We allow all integer shapes, or a fixed open cone of directions in shape space, provided such a nonempty cone avoids the identically forced site coincidences. The upper argument chooses a smaller full-dimensional box inside it.

The least span N of k copies with disjoint physical span intervals and admissible **union** satisfies

    N = Theta_F(k (log k)^gamma).

Admissible means that for each prime the marked set misses a residue; it does not mean all marks can occur as primes. The constants may depend on the fixed forms and allowed directions. The lower bound already follows if each copy contains the same marked submotif I attaining gamma and the union of just those submotifs is admissible. Thus a common missing residue for every full assignment is not needed in switch applications where the dense sites are fixed guards.

Examples:

| family | dense subbank | gamma |
|---|---|---:|
| translations of a fixed admissible six-site switch | all six, rank one | 6 |
| independent dilation and translation of that fixed shape | all six, rank two | 3 |
| fully variable six-site switch x+2·{0,m,2m−d,2m+d,3m,4m} | four guards rank two, or all six rank three | 2 |
| hypothetical five-site bank of those four guards and one mobile site | the four guards, rank two, not the full rank-three bank | 2 |

In the switch family 0<d<m, the two half-gap words are (m,m−d,m+d,m) and (m,m+d,m−d,m). Both yield first difference row (d,2d,d) and the same parity word, and the bounding gaps are fixed. The result gives a sharp intermediate exponent **3** for independently chosen dilations, between fixed translates and independent two-parameter shapes. It differs from using one common growing scale.

## Divisor weights with bounded means

Write w_C(h)=∏_(p|h)(1+C/p) for positive h. Every fixed power of this weight has bounded mean: enlarge C to C' for the power, expand over squarefree divisors, and use

    (1/B) ∑_(h<=B) w_(C')(h) <= ∑_(q>=1) (C')^omega(q) 1_{q squarefree}/q² < infinity.

We use one consequence repeatedly. In any fixed-rank affine lattice stratum in a box of side O(B), a nonconstant affine difference form takes each given value on O(B^(dimension−1)) points. Eliminate dependent coordinates by a fixed rational system; clearing fixed denominators makes the variable part integral. For actual integer differences, the cleared value is an integer multiple of the original, so the corresponding w_C only increases. Freezing all but one variable makes the signed value injective, with magnitude O(B); the mean bound controls every fixed power. A constant nonzero difference has a fixed weight and can be dropped. Hölder now bounds the sum of products of a fixed number of these weights by O(B^dimension). Terms where a marked difference is zero are excluded from that product. This is how we avoid a worst-case iterated-logarithm loss for small-prime collisions.

## Packing upper bound: use every possible overlap type, not just the full rank

Set B proportional to (log k)^gamma. In each interval of length O(B) consider Theta_F(B^(d+1)) parameter pairs (x,t) from a small full-dimensional box scaled by B, imposing a fixed congruence class at the finitely many primes <=2b. The local-obstruction assumption and CRT give such a class with a common missing residue at each small prime: for p>b any b-site configuration already misses. Choose x in one fixed congruence class too. Coordinates are translated by the box's origin when counting; the origin's residue only affects which lifts of x are chosen, not their count. For large B the distinct site forms are indeed distinct on the chosen box: different linear parts can be separated by choosing a direction away from the finitely many equality hyperplanes, and equal linear parts have different fixed constants.

Independently choose a uniform missing residue at each prime 2b<p<=bk. Every candidate motif survives all these choices with probability >=c_b (log k)^(-b), by Mertens and the fact each prime excludes at most b choices. Let Z count survivors in one box.

For a pair of parameter tuples, classify the exact coincidences between their marked sites. Suppose s sites are shared and their coincidence equations have linear rank r. Project the equation rows onto the first tuple's coordinates. The projected rows are precisely the coefficient rows of the s matched forms, so r>=s/gamma. There are O(B^(2d+2−r)) pairs on that affine stratum. Their b'=2b−s distinct sites have joint survival probability at most

    C (log k)^(-b') × ∏ over nonzero distinct-site differences D  of w_C(|D|).

Indeed when a prime sees no collision its local survival is 1−b'/p; at every collision prime the ratio to that value is <=1+C_b/p, and such a prime divides a nonzero difference of distinct sites. The preceding average-weight argument applies on this stratum (all sites are in the same physical box). Its joint contribution is consequently

    O(B^(2d+2−r) (log k)^(-2b+s))
        <= O(B^(2d+2) (log k)^(-2b)).

There are only finitely many types. Thus E Z² is bounded by a constant times (E Z)², and Cauchy–Schwarz gives a fixed positive probability that the box carries a motif. Place a suitable constant times k disjoint boxes and use the expected number of successful boxes. One common choice of missing residues produces at least k successful boxes; independence between boxes is neither true nor needed. Pick one motif per successful box. The union avoids the prescribed residue for primes <=bk and has too few marks to cover a larger prime.

## Packing lower bound: sieve only a dense submotif

Let I attain gamma, with s=|I| and r=r(I). Translate the whole set into [0,N]. At least k/2 copies have span <=B=2N/k. Fix one site of I as an anchor in each short copy. The span of the differences from that anchor has coefficient rank r−1, because the translation coefficient of every v_j is 1. Specify r−1 linearly independent actual differences (each O(B)), and the remaining differences are determined affine combinations of these. There are O(B^(r−1)) possibilities, regardless of how many irrelevant shape parameters were used.

For a fixed such pattern of s distinct sites, use the missing residues of the admissible marked union. The admissible anchor locations form a sieve of [0,N] excluding nu_p=|pattern mod p| classes. A uniform [Selberg upper bound](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/selberg%20sieve%20twin%20primes.pdf), in dimension s away from the collision primes, gives

    O_s(N/(log N)^s × ∏ over distinct differences D of w_C(|D|))
      + O_s(N^(1/5) (1+log N)^(2s−2)).

Here are details of uniformity in the chosen holes and in the shape. Take Selberg weights supported through Z=N^(1/10), using primes >2s. Residue counts in an interval give remainder O(nu(d)) at squarefree d, by CRT, independent of the names of the excluded classes; summing over two weight indices costs O(Z²(1+log Z)^(2s−2)) since nu(d)<=s^omega(d)<=tau_s(d). In the Selberg denominator take just divisors built from primes through y=Z^eta for a sufficiently small fixed eta. The untruncated Euler-product weight is ∏_(p<=y)(1−nu_p/p)^(-1) over these primes. Under its normalized independent divisor law the expected log divisor is ∑_(p<=y)(nu_p/p)log p=O_s(log y), so at least half this weight lies below Z by Markov. Comparing with dimension s and using that collisions only occur at primes dividing one of the differences gives the claimed bound on the reciprocal denominator.

Sum this bound over the short shapes. Their affine differences satisfy the same bounded-mean and Hölder argument, now in r−1 coordinates. Thus k<=C N B^(r−1)/(log N)^s (the polynomial-in-N error is smaller). Substitute B=2N/k to get N>=c k(log N)^(s/r)>=c k(log k)^gamma. This proves sharpness. For hidden first-row switches the four guard points are common to every bit assignment. Thus **one admissible assignment** already yields the lower bound k log²k; the upper construction makes every assignment admissible through an admissible union.

Archive connections:
- [Primitive Pollock pair correlations](https://github.com/eliottcassidy2000/math/commit/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50) suggested distinguishing actual coincidence strata from modular near collisions before averaging arithmetic pair costs.
- [Higher-rank affine Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/6a1e68b3464472ad23f738fbdec84ee8a637e36e) motivated separating the rank of a full chart from what is visible in marked restrictions. The rank here is ordinary rational coefficient rank, not a Frobenius orbit invariant.
- [Projective thinning: selector cost versus grid geometry](https://github.com/eliottcassidy2000/math/commit/3d5ac4ff0e268b0ac1ad93ea549ba0c7c9afdf6d) suggested holding the projected site data fixed before charging the arithmetic thinning. No identification with the projective selector is asserted.

The replay checks the coefficient-rank exponents of the table and an additional rank-three family.

```js
function rankReplay(){
 const rank=A=>{A=A.map(u=>u.map(BigInt));let r=0;
  for(let j=0;j<A[0].length&&r<A.length;++j){
   const k=A.findIndex((x,i)=>i>=r&&x[j]!==0n);if(k<0)continue;
   [A[r],A[k]]=[A[k],A[r]];const p=A[r][j];
   for(let i=r+1;i<A.length;++i){const q=A[i][j];if(q!==0n)A[i]=A[i].map((v,h)=>p*v-q*A[r][h]);}
   ++r;
  }return r;
 };
 const density=A=>{let s=0,r=1,mask=0;
  for(let b=1;b<1<<A.length;++b){const P=A.filter((_,i)=>b>>i&1),q=rank(P);if(P.length*r>s*q){s=P.length;r=q;mask=b;}}
  return [s,r,mask];
 };
 const guard=[[1,0,0],[1,1,0],[1,3,0],[1,4,0]];
 const families=[Array.from({length:6},()=>[1]),[0,2,3,5,6,8].map(z=>[1,z]),[...guard,[1,2,-1],[1,2,1]],[...guard,[1,2,1]],Array.from({length:7},(_,j)=>[1,j,j*j])];
 const expected=[[6,1],[3,1],[2,1],[2,1],[7,3]];
 return families.map((A,i)=>{const [s,r,mask]=density(A),[a,b]=expected[i];if(s*b!==a*r)throw Error("density");return {s,r,mask};});
}
console.log(rankReplay());
```
