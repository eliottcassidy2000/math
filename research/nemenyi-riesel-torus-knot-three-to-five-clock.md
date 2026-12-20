# An exact 3→5 transition: the torus-knot factor of a Riesel clock

**Result.** Using only prime divisors of (2^{24}-1), the archived 24-clock admits full Riesel covers. Replace the ternary axis in (24=8\cdot3) by the pentagonal axis in (40=8\cdot5): using only prime divisors of (2^{40}-1), the best cover hits **39 of 40** exponents. There are exactly **960** maximizing labeled phase assignments, or **24** up to common translation. This is a restriction on the named prime support, not a nonexistence claim for Riesel numbers or covers with other periods.

## Knot factor and the missing cell

Normalize the [Alexander polynomial of a torus knot](https://web.math.princeton.edu/~petero/GridHomologyBook.pdf#page=31) to constant term 1. At (t=2) its formula gives the exact factorization
[
2^{8m}-1=(2^8-1)(2^m-1)\Delta_{T(8,m)}(2)\qquad(m\text{ odd}).
]
For (m=3) the knot factor is (3\cdot13\cdot241); for (m=5) it is (5\cdot11\cdot41\cdot61681). The factors 3 and 5 respectively are **shared** with (2^8-1=3\cdot5\cdot17); neither buys a new prime label. The exact orders of 2 are

| Clock | Pure dyadic orders | Orders divisible by odd axis |
|---|---|---|
| 24 | 2, 4, 8 (primes 3, 5, 17) | 3, 12, 24 (7, 13, 241) |
| 40 | 2, 4, 8 (primes 3, 5, 17) | 5, 10, 20, 40 (31, 11, 41, 61681) |

A prime can serve only one residue class modulo its order, because (k2^n\equiv1\pmod p) determines one exponent class if it has a solution. The three dyadic classes cover at most seven of the eight rows in the CRT board ((n\bmod8,n\bmod m)). On **each** uncovered dyadic row, every prime from the right-hand column can cover at most one cell: it fixes a residue modulo (m). Three such labels can fill the three cells when (m=3). Four such labels leave at least one empty when (m=5), even though the reciprocal density sum in period 40 is (5/4>1).

For a witness, use phases 0 mod 2, 1 mod 4, 3 mod 8, leaving only the row 7 mod 8. The phases 0 mod 5, 1 mod 10, 7 mod 20 and 23 mod 40 fill four distinct cells of it; the unique miss is **39 mod 40**. Any optimum must leave exactly one dyadic row, which uniquely determines the three dyadic phases, and then assign distinct odd-axis residues to the four other primes. This gives (8\cdot5\cdot4\cdot3\cdot2=960). Common translation acts freely because orders 8 and 5 both occur, giving 24 orbits. The same argument counts (8\cdot3!=48) full labeled covers at period 24, or two up to translation, agreeing with the [archived harmonic wheel](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md). Counting a higher power of an existing dyadic prime as an extra label cannot fill the miss: any exponent hit by that power must already be hit modulo its underlying prime.

## Bridges with explicit scope

- **Odd cycles and tilings.** The odd factor is literally a 3- or 5-cycle in the marked CRT board, not a Petersen graph or a Platonic skeleton. The switch from full coverage to one missing cell is exact. It respects the archive's [separation of degree, girth, duality and curvature](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md). The linked [hexagon certificate](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/README.md) keeps separate rhombus inventories; the [four-way junction](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/four-way-junction/README.md) marks a contact that does not follow from knowing the area or the tile count of a [perfect square](https://github.com/platers/mondrian-problem). Those are analogous bookkeeping choices, not reductions to the arithmetic wheel.
- **Tournament topology.** Reachability defines a preorder and hence an Alexandrov topology. Its indistinguishability classes are exactly the strong components, and these components form a chain. A strong tournament gives the indiscrete topology; a transitive tournament gives the maximal chain topology, **not** the discrete topology for more than one vertex. In fact any partition into (k) ordered strong blocks gives exactly (k+1) opens. Thus an orientation can retain many different arcs even when its reachability topology has lost them all.
- **Elliptic/tower analogy.** In the archived [marked phase comparison](https://github.com/eliottcassidy2000/math/blob/5dcd0d5d8f77bbc06458293f2ad3ead42dd439b0/research/nemenyi-riesel-obstinate-primes-marked-clock.md), an abstract automorphism group loses which clock move was named. The analogous local sign loss for elliptic curves is exact: at a good prime where a quadratic twist has sign −1, both normalized Frobenius eigenvalues change sign. The symmetric-power trace changes by ((-1)^m). On the tournament side a nonsquare multiplier reverses a Paley tournament over a field of order (3\bmod4), while every converse-invariant statistic forgets that reversal. These are sign quotients, not an identification of a tournament with a curve or an implication for zeros of (L)-functions.

## Integer replay
```js
function factor(n){const a=[];for(let p=2n;p*p<=n;p++){let e=0;
 while(n%p===0n){n/=p;e++;}if(e)a.push([Number(p),e]);}
 if(n>1n)a.push([Number(n),1]);return a;}
function ord(p){let a=2%p,d=1;while(a!==1){a=2*a%p;d++;}return d;}
const q=JSON.stringify;
const A=factor(2n**24n-1n).map(([p,e])=>[p,e,ord(p)]);
const B=factor(2n**40n-1n).map(([p,e])=>[p,e,ord(p)]);
if(q(A)!=="[[3,2,2],[5,1,4],[7,1,3],[13,1,12],[17,1,8],[241,1,24]]"||
 q(B)!=="[[3,1,2],[5,2,4],[11,1,10],[17,1,8],[31,1,5],[41,1,20],[61681,1,40]]")throw Error([A,B]);
const r=[0,1,1,3,0,7,23],miss=[];
for(let n=0;n<40;n++)if(!B.some(([, ,d],i)=>n%d===r[i]))miss.push(n);
if(String(miss)!=="39")throw Error(miss);
```


## Sharp repair: one more binary level, exactly two new primes

No single new prime can repair a period-40 cover from this support, even if allowed arbitrary order. At least one entire progression (n\equiv h\pmod{40}) is uncovered. A new period (d) hits that progression either nowhere or at density (\gcd(d,40)/d) within it. Since the old support already contains all primes of order dividing 40, every new prime has (d/\gcd(d,40)\ge2). To repair with two primes they must each cover exactly half of this progression, so their orders divide 80 but not 40. The only such orders are 16 and 80, and the only primes of these orders are **257** and **4,278,255,361**, respectively: they are the prime values of (Phi_{16}(2)) and (Phi_{80}(2)). Trial division through the square root verifies the latter prime, and the order checks are included below.

The old optimizing phases leave (n=39\pmod{40}). Assign 7 mod 16 to 257 and 79 mod 80 to 4,278,255,361. These hit respectively the 39 and 79 classes mod 80. Thus **two additional primes are necessary and sufficient, and the pair is unique**. The base must be a 39-of-40 optimum: if it leaves two or more progression holes, the order-80 prime cannot help on more than one of them and neither of the new primes can fill either hole alone. Each of the 960 base assignments has exactly two choices of which half to give the order-80 prime. Thus the 80-clock has 1,920 labeled repairs, or 24 up to common translation. The 3→5 move introduces a deficit that is resolved not by reusing a label, but by lifting a marked row one binary level.

```js
const q=4278255361n;
if(q!==2n**32n-2n**24n+2n**16n-2n**8n+1n)throw Error("Phi80");
for(let d=2n;d*d<=q;d++)if(q%d===0n)throw Error("not prime");
function order(p){let a=2n%p,i=1;while(a!==1n){a=2n*a%p;i++;}return i;}
if(order(257n)!==16||order(q)!==80)throw Error("order");
for(let j=0;j<80;j++)if(j%40===39&&j%16!==7&&j%80!==79)throw Error("hole");
```
