# Sparse and one-lane-erasure robust elliptic trace banks

Extend [Riemann's multiquadratic criterion and unique mod-24 triple](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md). The local read is [Gauss's Paley / marked two-shore construction](https://github.com/eliottcassidy2000/math/blob/e91f757e473ed02696e92c992e730c1c23f619c6/research/gauss-elliptic-two-octal-trace-lanes.md), which encodes every local trace even at primes 1 mod 4. The results below concern an infinite exact trace stream and identification up to Q-isogeny; they do not supply a rank algorithm or a proof of BSD.

## Counting all minimum banks

Let L/Q be multiquadratic of binary Galois rank d≥2, A=Gal(L/Q). Let r be the number of quadratic characters of A corresponding to imaginary CM fields that occur over Q. By the [rational CM class number one list](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/elliptic-k3-surfaces-associated-with-the-product-of-two-elliptic-curves-mordellweil-lattices-and-their-fields-of-definition/A5C4A0F2BA2DD613BBA2A5B83181DB86), the only possible squareclasses are −1,−2,−3,−7,−11,−19,−43,−67,−163. These nine squareclasses are independent in Q*/Q*²: each except −1 has its own distinct prime valuation. Hence any r of them included in the character group of A are independent.

**Theorem.** The minimum cardinality of a sufficient trace bank is d, and the exact number of unordered banks of size d is

```
B(d,r) = 1/(d-r)! × product_(j=r)^(d-1) (2^d - 2^j).
```

The empty product equals one. By Riemann's criterion a sufficient S spans A, and S intersect ker(chi) spans the kernel of each CM character chi. For a size-d bank, S is a basis. Therefore each CM character must be one of the dual basis vectors: it vanishes on exactly d−1 members. Conversely completing the independent CM characters to a dual basis and taking its primal basis satisfies all conditions (the degenerate kernel case cannot occur for d≥2). Fix the r named characters as the first r entries of a dual basis. There are product_(j=r)^(d-1)(2^d−2^j) ordered completions; the remaining d−r entries can be permuted freely without changing the resulting unordered basis, giving the formula.

For completeness, the criterion relies on Chebotarev, Faltings semisimplicity/isogeny and the trace pairing on the irreducible constituents over G_L. A non-CM restriction is irreducible and the observed cosets generate the whole quotient. A split CM restriction has two distinct characters and only the index-two stabilizer has nonzero trace; visible generating cosets determine their actions. A missing span gives an invisible quadratic twist. The criterion is not based on a numerical analogy.

In particular the compositum of all nine rational CM fields has d=r=9. Exactly one unordered nine-lane trace bank works minimally: the nine dual coordinate elements. In the full prime set, Chebotarev gives density 9/512 ≈ 1.76%. Adjoin any number of independent additional squareclasses, e.g. positive primes not among the nine CM values. The same argument gives a sufficient bank of density d/2^d, tending to zero. This is a sequence of different fixed positive-density prime sets, not identification from an unspecified density-zero set.

## Repair after one entire observed class is lost

Fix any one of these minimal bases B={e_1,...,e_d} with the first r dual coordinates corresponding to CM fields. Assume r≥3. We now require that the bank still identify all curves after **any one selected lane is erased**. This is an erasure of the whole infinite trace stream in a known class, not an error in one prime trace.

Among banks containing B, the exact minimum size is d+m, where m is the least integer with

```
binomial(m,floor(m/2)) ≥ r .
```

Proof: write the extra lanes as m columns of a binary matrix, with row i the pattern v_i in the ith coordinate. For each CM i≤r, the kernel is the span of e_j for j≠i. Upon erasing e_j, j≠i, we must have at least one extra lane in this kernel with jth coordinate one. This is exactly the requirement that v_j has a one outside v_i. For i,j both CM this imposes pairwise incomparability of the r row patterns, hence Sperner's bound. Conversely choose r distinct rows from the middle layer of {0,1}^m, and set every remaining (non-CM) row to all ones. Then for each CM i and j≠i the required outside-one condition holds. Erasing a basis lane can be repaired globally too, since every row has a one; erasing an extra leaves the original basis intact. Thus the criterion remains true after every one-lane deletion.

The extra columns can be chosen distinct, nonzero, and different from every basis vector: for r≥3 the minimal m satisfies m≥3 and r≥m. First choose the m cyclic intervals of length floor(m/2) when m≥4, then any remaining middle-layer rows; when m=3 use all three two-element subsets instead. Each coordinate appears in at least two of these rows, and the column patterns are distinct. Extra columns therefore represent genuinely new lanes. For the lower bound, no extra lane bank with fewer columns can supply the required antichain; for completeness Sperner's bound follows by counting maximal chains: each size-k set belongs to k!(m−k)! chains, and an antichain meets each chain at most once. This proof is exact **within banks containing the minimal dual basis**; no global optimality is claimed if all lanes can be rearranged.

For the nine-CM compositum, m=5 since C(4,2)=6<9≤10=C(5,2). Thus 14 lanes suffice and are necessary with the nine-lane backbone retained. Density 14/512 ≈ 2.73%. Even after adding independent non-CM coordinates, the same five extra lanes suffice, giving (d+5)/2^d.

## Mod-24 finite check

The three CM fields are Q(i), Q(sqrt(-2)), Q(sqrt(-3)); the fourth imaginary subfield Q(sqrt(-6)) does not occur over Q. The dual basis is {13,17,19}. Its three pairwise products are the three repair lanes. Explicitly they are 5,7,11. Among all 256 subsets of the eight odd residue classes, 56 satisfy the (ordinary) criterion: counts by size 3 through 8 are 1,8,19,19,8,1. The robust six-lane bank {5,7,11,13,17,19} works after deletion of any one member.

```js
const U=[1,5,7,11,13,17,19,23];
const K=[r=>r%4===1,r=>[1,3].includes(r%8),r=>r%3===1];
function span(S){let a=new Set([1]);for(let r of S)for(let t of [...a])a.add(t*r%24);return a;}
const good=S=>span(S).size===8&&K.every(k=>span(S.filter(k)).size===4);
let hist={},robust=[];
for(let m=0;m<256;m++){let S=U.filter((_,i)=>m>>i&1);if(good(S))hist[S.length]=(hist[S.length]||0)+1;
 if(good(S)&&S.every((_,i)=>good(S.filter((_,j)=>i!==j))))robust.push(S);}
const least=Math.min(...robust.map(S=>S.length));
if(JSON.stringify(hist)!=='{"3":1,"4":8,"5":19,"6":19,"7":8,"8":1}'||least!==6)throw Error("classification");
console.log(hist,robust.filter(S=>S.length===least));
```

Here the finite check additionally establishes global minimum six for this specific quotient. The general d+m lower bound above deliberately retains the prescribed basis. This is a structural bridge from exact local tournament reads and finite binary relational geometry to global isogeny identifiability. It does not turn this resulting sparse infinite bank into a finite rational-point algorithm.
