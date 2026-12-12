# The 1024 cube clock is isolated: exact signed gap and a 34-residue shadow

2026-12-12. This sharpens the old [binary/decimal comma](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/04-computation/bases_s116h.py) and [2^10−10^3=4! audit](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/04-computation/rigor_check.py) in a different deformation: keep the factor 2^X but allow the signed coefficient to vary. The accelerated odd Collatz step is the exact algebraic dictionary; this is not an orbit convergence result.

## Exact integral rigidity

Let X,Y be positive integers and D an odd integer. In
```
2^(3X+1) = (3X+1)^Y + D·2^X,
```
the only solution with |D|<19,454,403 is **(X,Y,D)=(3,3,3)**. The closest other odd defect is **−19,454,403** at X=Y=7. The next *positive* odd defect after 3 is **2^91−17^15**, at (X,Y)=(45,15).

To prove this, write a=v₂(3X+1), m=(3X+1)/2^a. Oddness of D forces aY=X. In particular X,a,Y are odd, and m is exactly the [first odd Collatz iterate](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/05-knowledge/results/collatz_blueprint_20260921_affine.md) of X. The defect becomes
```
D = 2^(2X+1) − m^Y,
D / 2^(2X) = 2 − (m/4^a)^Y.
```
If m≤4^a then, since m is odd, D>2^(2X). If m>4^a, its odd lattice spacing forces m≥4^a+1 and 3aY+1>8^a. The following universal bounds apply for admissible X≥5:
- a=1 gives Y=X≥5 and (m/4)^Y≥(5/4)^5>17/8.
- a=3 gives Y≥57 and (m/64)^Y≥(1+1/64)^57>17/8, just by keeping the first three binomial terms.
- a≥5 gives 2^a≥6a, hence Y≥2·4^a. Bernoulli's inequality gives (m/4^a)^Y≥3.

Thus the normalized negative defect is below −1/8. For X≥15 its magnitude already exceeds 2^27, bigger than the candidate at seven. For X<15, the admissible cases are exactly 3,7,11; the third has D=2^23−17^11. This proves the closest signed result, including the entire ±100 coefficient window.

For the next positive defect, a=1 contributes none beyond three. When a=3 the conditions include X≡13 mod 16 and 3|X, so the first possible X is 45. When a≥5, the odd part is congruent to 2 mod 3 (a odd), so m≥5, hence X≥53. At X=45 the actual odd part is 17<64, giving the claimed positive defect. Any later positive defect exceeds 2^(2X), more than the value at 45.

## Decimal projection: 50 clock positions, exactly 34 defect residues

Restrict to the branch a=1, equivalently X≡3 mod 4. Then Y=X and D(X)=2^(2X+1)−((3X+1)/2)^X has period **200** on this branch as a residue modulo 100. The least period is indeed 200 in X: changing X by a multiple of 4 changes m by half that shift times three; D modulo 20 distinguishes all ten branches modulo 40, and at least one of those branches has a full five-cycle under the shift by 40.

Here is the finer count. Put X→X+40; then m→m+60. The power of two stays fixed mod 100, and modulo 25 the other power changes by
```
(m+60)^X − m^X = 10 X m^(X−1)   (mod 25).
```
The replacement of exponent X+40 by X is valid mod 25 for units (Euler period 20), and both sides vanish for m divisible by five since X≥3. The displayed increment is constant along each 40-step cycle modulo 25. Modulo 4, the defect stays fixed. Hence among the ten seed classes modulo 40, four collapse to one residue (X≡0 or 3 mod 5) and six traverse five distinct residues. The ten seed classes are disjoint in their images modulo 20: the power of two is 8 mod 20, while m runs through the ten odd residues and m^X≡m³ mod 20 gives a permutation of them. Therefore there are **4+6·5=34 distinct residues**. The four repeated readings are 3,41,53,91. The residue 89≡−11 occurs exactly at X≡199 mod 200 on this branch; the nearest negative defect is 97≡−3 mod 100.

This is an exact 34 with a different partition from the [Golay centroid 34](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md). The decimal count has four singleton branches and six five-cycles, whereas that side of the Golay split has one singleton and three 11-orbits under its affine clock. There is no clock-preserving identification just from the cardinality.

## The remaining 24 really has a four-port dictionary

The original remainder 24=3·8=4! can be read literally on the [tetrahedral cuff carrier](https://github.com/eliottcassidy2000/math/blob/812ba29cd0171c527da6653d0a38236765a830ca/05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md). S4 acts transitively on the three partitions of four ports into opposite pairs. After choosing one of the three output pairings, eight permutations remain: exchange the two pairs, and independently flip each pair. Those are three binary decisions and form the order-eight dihedral stabilizer, **not** a commutative three-bit subgroup. This gives a literal 3×8 accounting of the residual 24. It does not identify the 1,000 cubic states with tournament orientations or explain the isolated arithmetic equality.

## Replay
```js
function v2(n){let a=0;while(!(n%2)){n/=2;a++;}return a;}
const admissible=x=>{if(!(x%2))return null;const a=v2(3*x+1);if(x%a)return null;return [a,x/a,BigInt((3*x+1)/2**a)];};
function defect(x){const [a,y,m]=admissible(x);return (1n<<BigInt(2*x+1))-m**BigInt(y);}
const ok=x=>{if(!x)throw Error("check failed");};
ok(defect(3)===3n&&defect(7)===-19454403n&&defect(45)===(1n<<91n)-17n**15n);
ok([1,5,9,13].every(x=>admissible(x)===null));
const cells=new Map();
for(let x=3;x<203;x+=4){
 const d=Number((defect(x)%100n+100n)%100n);
 cells.set(d,(cells.get(d)||0)+1);
}
ok(cells.size===34&&[...cells].filter(([_,m])=>m===5).map(([d])=>d).sort((a,b)=>a-b).join()==="3,41,53,91");
ok(Number((defect(199)%100n+100n)%100n)===89);
console.log([...cells].sort((a,b)=>a[0]-b[0]));
```
