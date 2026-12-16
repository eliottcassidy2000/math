# Mixed Gilbreath packet trains: exact asymptotic stride and the first conflict term

The [finite-wheel minimum-cycle study](https://github.com/eliottcassidy2000/math/blob/bb828fadbd7ffc25cc2ace231280419c008c051e/research/gilbreath-mixed-packet-tight-seam-and-minimum-wheel-cycle.md) shows divergence of the optimal mean stride as new primes are imposed. Its growth is **(log y)^7**, with an explicit first correction from the unique 12-mark clash.

Use the two six-gap packets (types 3 and 6), in half-offset units,
```
E₃ = {0,3,8,18,29,32,53}
E₆ = {0,6,14,27,41,47,71}
D  = ((60,63),(72,75)).
```
Here D is the matrix of pairwise minimum starts-to-starts displacements. Screen every mark at every prime through y, and define
```
r_y(S) = ∏_(5<p≤y) (1 − |S mod p|/p)
A_y = r_y(E₃)+r_y(E₆),
U   = E₃ ∪ (18+E₆) = {0,3,8,18,24,29,32,45,53,59,65,89},
B_y = r_y(U).
```
Let T_y be the least asymptotic starts-to-starts half-stride per packet in this finite wheel, with arbitrary type order and seams. Then
```
1/T_y = (A_y − B_y)/15 + O((log y)^−13),
T_y   = 15/A_y + 15 B_y/A_y² + O(log y).
```
In particular A_y is asymptotic to a positive constant times (log y)^−7 by Mertens' product theorem; B_y is asymptotic to another positive constant times (log y)^−12. The correction in the second display is positive and of order (log y)^2. The same formulas up to the shown error apply to least mean seam half-gap, since the packet lengths are bounded. This is a fixed finite-wheel statement for each y followed by y→∞, not a claim of consecutive primes.

## Static candidates and their conflicts

The mod-3 and mod-5 conditions put the packet starts in two specified classes modulo 15: after translation type 3 starts in class 0, type 6 in class 3. These classes follow from D_ab modulo 15, or from the common missing residues at 3 and 5. At each prime 5<p≤y choose the unused residue, then use CRT to translate all those residues to zero. This just shifts the two start classes together modulo 15; their relative offset remains 3. Consequently we lose no optimal walks by fixing the wheel this way.

Within one period the density of all static candidates of type a is r_y(E_a)/15 by CRT. A pair of starts of types a,b at forward displacement h is in conflict exactly when 0<h<D_ab. Possible h are in the prescribed class D_ab modulo 15. A legal train cannot contain any conflict: nonconsecutive starts are at least twice the smallest D apart, already larger than the largest D. Conversely a conflict-free set of candidates, read in increasing order, has legal transitions. This includes candidates across the period seam. Thus maximizing the candidate density after deletions is equivalent to minimizing mean stride. The argument needs no assumption that independently optimal pairwise seams compose.

There are only fifteen potentially conflicting displacement types. The integer calculation below shows that the only one whose two packets share two marks is (a=3,b=6,h=18), which has union U of 12 marks. All other conflict shapes have at least 13 distinct marks. The conflict edges of this one type form a matching across the period: a 3-candidate can only be a source at its own start, a 6-candidate can only be a target, and the displacement is fixed. Their density is B_y/15. One endpoint per edge must be deleted, and deleting that many clears **all** edges of this type with no double counting.

For any other shape S, its conflict density is r_y(S)/15=O((log y)^−13); it can also be zero because of a small prime. This follows from Mertens because all residues of S are distinct once p exceeds its finite span. Deleting one endpoint for each remaining edge gives the matching upper estimate for the number of deletions. Make the deletions periodically; both the bound from the unavoidable matching and the constructed set apply to the least cycle mean of the wheel. The inversion error is O((log y)^−13/A_y²)=O(log y); the quadratic term in B_y/A_y is smaller. For the correction itself U is admissible at all p>5: at 7 and 11 its sizes are 6 and 9, and p≥13 is larger than its cardinality.

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]];
const D=[[60,63],[72,75]];
const clashes=[];
for(let a=0;a<2;a++)for(let b=0;b<2;b++)
 for(let h=D[a][b]%15||15;h<D[a][b];h+=15){
  const S=[...new Set(E[a].concat(E[b].map(x=>x+h)))].sort((x,y)=>x-y);
  clashes.push([a,b,h,S]);
 }
const small=clashes.filter(x=>x[3].length<13);
if(clashes.length!==15||small.length!==1||
   JSON.stringify(small[0])!==JSON.stringify([0,1,18,[0,3,8,18,24,29,32,45,53,59,65,89]]))
 throw Error('overlap census');
```

Equivalently, the leading constant is 15/(C₃+C₆), with C_a = ((15/4)e^(−γ))^7 times the absolutely convergent product over p>5 of (1−|E_a mod p|/p)/(1−1/p)^7. The rare matching of near starts gives a separate explicit cost beyond the two individual singular-series densities. Neither density is a lower bound for actual prime trains.
