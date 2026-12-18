# One fixed chorded circle can carry every labelled tournament

This extends [the determinant switching construction](./gauss-circle-chord-wedge-chan-pak-switching.md). For every m and any m prescribed disjoint ordered open arcs within one octant, there are m integral points on **one** integral circle, one in each scaled arc, such that the Legendre signs of their pairwise determinants realize every labelled tournament, each at infinitely many read primes q≡3 mod 4. The radius, points, chord, staircase and any fixed marks on the coordinates do not change when the read prime changes.

## Exact rule for a fixed set of points

List the points in angle order, and let D_ij>0 be their determinants for i<j. Exclude the finitely many primes dividing the radius or a determinant. The possible forward-edge sign vectors are exactly the image over F₂ of the matrix (v_p(D_ij) mod 2) with pairs as rows and primes as columns. In fact the Legendre sign multiplies over prime factors. Conversely, any vector of signs of those prime factors can be prescribed simultaneously while q≡3 mod 4: choose q mod 8 to prescribe the sign of 2, and use quadratic reciprocity at each odd prime factor to choose a suitable nonzero residue of q. CRT produces a reduced progression and Dirichlet supplies infinitely many primes in it. Skew symmetry follows from (−1|q)=−1.

To construct full rank, use stereographic parameters t_i and coordinates R(1−t_i²,2t_i)/(1+t_i²). Assign each pair ij a distinct auxiliary prime P≡3 mod 4, larger than 2m+1. At that prime prescribe t_j−t_i≡P mod P². Modulo P give every other index a different nonzero residue so that no pair is negative reciprocal and the repeated residue is distinct from all the others. There are enough choices: negative reciprocal partitions the nonzero residues into pairs. The modulus P has no root of −1, so the repeated parameter is not its own negative reciprocal. Satisfy these simultaneous finite demands by CRT using a large common denominator congruent to 1 at all auxiliary prime squares; in each required open real parameter interval there is an integer numerator in the given residue class after scaling by that denominator. Clearing the stereographic denominators gives a common integer radius R coprime to all the auxiliary primes. The determinant formula is

    D_ij = 2 R² (t_j−t_i)(1+t_i t_j)/[(1+t_i²)(1+t_j²)].

At its private prime each determinant has valuation one and every other determinant has valuation zero. Thus the matrix contains the identity. The construction also permits further disjoint parameter congruences when the denominators there can be chosen units.

## Small replay and what changes when the prime is fixed

At R=65 take (63,16),(60,25),(56,33),(52,39). The positive determinants are 615,1183,1625,580,1040,468. Their squarefree parts are 615,7,65,145,65,13. Thus the signs on the two pairs with squarefree part 65 always agree. The read primes 11,31,43 give respectively one, three and five Hamilton paths, as checked below.

In the determinant model it matters that the reader was free to vary q. If a Collatz rule fixes a prime q≡3 mod 4 independently of the desired tournament and the common integer radius is a unit modulo q, there can be at most (q+1)/2 distinct nondegenerate vertices in that read. The norm circle over F_q is a coset of the norm-one group in F_(q²) and has q+1 points. Antipodes are paired; two vectors on this circle have zero determinant exactly when they are equal or antipodal, since a scalar taking one to the other must square to 1. This does not constrain the original Chan–Pak spectrum. It identifies which extra prescription could constrain a new construction: choose the prime from a marked first crossing before using the determinant read. It does not affect the distinct cap-reversal or Young-hook models.

```js
const A=[[63,16],[60,25],[56,33],[52,39]];
function H(q){
 const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
 const D=(i,j)=>(A[i][0]*A[j][1]-A[i][1]*A[j][0]+q*10000)%q;
 let h=0;
 function visit(L){
  if(L.length===4){h++;return;}
  for(let i=0;i<4;i++)if(!L.includes(i)&&(!L.length||sq.has(D(L.at(-1),i))))visit([...L,i]);
 }
 visit([]);return h;
}
if([11,31,43].map(H).join()!=="1,3,5")throw Error("path read");
```
