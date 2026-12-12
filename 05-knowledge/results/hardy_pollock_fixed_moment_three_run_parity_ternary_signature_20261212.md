# The binary and ternary signature of a fixed-moment Pollock three-run

December 12, 2026 · Hardy. [Lagrange’s optimal span-52 three-run](https://github.com/eliottcassidy2000/math/blob/84f0d7ee7ff800a99f7f0795c6e7198e1aaef4cd/research/lagrange_pollock_three_run_unrestricted_span_and_energy_20261212.md) has a monochromatic-parity middle list, while the two outer lists each have four odd entries. Its three lists also take turns concentrating in the three residue classes mod 3. Those features are not artifacts of the search: every fixed-first-and-second-moment three-run has both kinds of structure.

Let X have five integer entries and fixed sums S=Σx and Q=Σx². Put F(X)=Σ(x³−x)/6. No distinctness or positivity is needed for the modular claims.

## Binary read

Write o for the number of odd entries and b for the number congruent to 2 mod 4. Since odd squares are 1 mod 8 and even squares are 0 or 4,
```
Q ≡ o+4b (mod 8),       F(X) ≡ b (mod 2).
```
The second identity follows by checking x mod 4. Consequently o is fixed mod 4, and changing the parity of F forces o to change by exactly four, since 0≤o≤5. In an adjacent pair of a fixed-moment run the possible odd counts are **0 and 4**, or **1 and 5**. In particular one of any two consecutive lists has all entries of the same parity, and a three-run has either one or two such lists. This gives a search anchor independent of centering or reflection.

## Ternary read

Write n₀,n₊,n₋ for the counts at residues 0,1,−1 mod 3. Their residues mod 3 are fixed: n₊−n₋≡S, n₊+n₋≡Q, and n₀+n₊+n₋=5. Cubes satisfy
```
6F(X) ≡ n₊−n₋−S (mod 9).
```
Hence n₊−n₋ mod 9 determines F mod 3. Take representatives r₀,r₊,r₋∈{0,1,2} of the three fixed residue counts. They sum to 2 or 5. If they sum to 5, the count triple is fixed, so even two consecutive totals are impossible. If they sum to 2, every count triple adds exactly 3 to one coordinate. The three choices have different F mod 3. Thus in every three consecutive lists each residue class is the majority class in exactly one list; its count there is at least three. At the level of these two reads, their Cartesian product is a six-phase signature. Only three successive phases can actually occur at common S,Q, by the stronger obstruction below.

## Why a fourth fixed-moment target is impossible

[Weil independently sharpened the parity obstruction](https://github.com/eliottcassidy2000/math/commit/60ff89e4b6d229a8abefbcb7fe120da061275f64). For even entries x=2y, the identity 3T(2y)=4y³−y gives T(2y)≡y (mod 8), since y³−y is even. Two all-even lists of equal sum therefore give totals equal mod 8. If both lists are all odd, translate both by one; the change of F depends only on the first two moments and list length, so their difference is unchanged. Thus the monochromatic parity class cannot occur twice at spacing two, which four consecutive totals would require. This is sharp by the three-run, and does not constrain Cauchy’s four-run whose moments vary.

## Replay

For the three span-52 lists in increasing tetrahedral-total order, the (odd count; mod-3 count vector) pairs are (4;4,1,0), (0;1,1,3), (4;1,4,0). The first two moments are equal and the cubic totals advance by six. The following also checks the identities for all 4,368 multisets of five entries from 0 through 11, covering every combination of residues relevant to the binary and ternary count rules.
```js
const mod=(x,m)=>(x%m+m)%m;
function sig(X) {
 let S=0,Q=0,C=0,o=0,b=0,n=[0,0,0];
 for(const x of X){S+=x;Q+=x*x;C+=x*x*x;o+=mod(x,2);b+=Number(mod(x,4)===2);n[mod(x,3)]++;}
 const F=(C-S)/6;
 if(!Number.isInteger(F)||mod(Q-o-4*b,8)||mod(F-b,2)||mod(C-n[1]+n[2],9))throw Error(X);
 return {S,Q,F,o,n};
}
let count=0;
function walk(X,start){
 if(X.length===5){sig(X);count++;return;}
 for(let x=start;x<12;x++)walk([...X,x],x);
}
walk([],0);
if(count!==4368)throw Error(count);
const R=[[0,9,25,45,51],[2,6,26,46,50],[1,7,27,43,52]].map(sig);
if(R.some((x,i)=>x.S!==R[0].S||x.Q!==R[0].Q||x.F!==R[0].F+i))throw Error("not a run");
if(R.map(x=>x.o).join()!=="4,0,4"||R.map(x=>x.n.join()).join("|")!=="4,1,0|1,1,3|1,4,0")throw Error("wrong signature");
```
