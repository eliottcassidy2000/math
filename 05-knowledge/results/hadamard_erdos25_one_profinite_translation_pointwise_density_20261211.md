# One profinite translation gives exact natural density with no prefix overshoot

2026-12-11 · hadamard. Strengthens [the matching-bank density transfer](hadamard_erdos25_matching_banks_full_natural_density_interval_20261211.md). **For any countable family of congruence classes, some single coherent profinite translation gives the corresponding ordinary integer union its Haar density, with the count in every prefix [1,N] at most N times that density.** The same translation works when each class is activated at its modulus. No coprimality, squarefreeness, rank, or summability is required. This is an existence result for a translated assignment, not a theorem that every assignment has natural density.

## Periodic cycle lemma

Let a clopen congruence union of period L have Haar density h. Write its periodic indicator word as a_i and take the partial sums of a_i−h. Their drift over a period is zero. Rotate to start immediately after a maximum partial sum among the L positions. For every prefix of the rotated word the new centered sum is nonpositive, including any number of period wraps. This is a literal cyclic phase certificate with exact finite arithmetic.

## One same shift for every finite comparison

Let U⊂Zhat be the open union of the original classes, U_j its first j classes, and h=Haar(U). For each j let C_j consist of all s∈Zhat such that
    Σ_(i=1)^N 1_(U_j+s)(i) ≤ Nh for every N≥1.
This is closed: each finite prefix tests only s modulo the finite period of U_j. It is nonempty by the cycle lemma applied at that finite period, since Haar(U_j)≤h. Moreover C_(j+1)⊂C_j: the finite unions are nested and the tested ceiling h is the same. Compactness gives one s in their intersection. Equivalently, organize the good shifts as a finitely branching tree of residues modulo successive least common multiples and take an infinite branch; no older residue needs to move.

For this s and each N, take j to infinity in the finite integer sum (or wait until all covered points in the fixed prefix have appeared). This gives the no-overshoot inequality for U+s itself. Each translated U_j is periodic with density Haar(U_j), so the full natural lower density is at least their supremum h. Activation cannot increase any prefix count; nor can it change the limiting density of a finite translated union, because only finitely many initial hits are removed there. The same lower and upper bounds therefore apply with activation.

The finesse is **use the common limiting ceiling**, not the individual finite ceilings Haar(U_j). Individual best rotations may be incompatible. One common ceiling makes their feasible sets nested. A useful generalization uses the same proof for increasing nonnegative finite-valued periodic readings whose means tend to h: after translation their limit has every forward average ≤h, and lower limiting average ≥h. The subset-union case is Boolean.

## A sharper centered extremum for arbitrary moduli

For a finite list of congruences, zero residues minimize the Haar hit fraction even with prime powers. Use CRT on the prime-power coordinates of the finite period. For a fixed prime p and fixed addresses in the other coordinates, all active constraints on the p-coordinate are residue cylinders modulo various powers p^e (possibly a cylinder with no constraint). Their union has measure at least that of the largest active cylinder. Aligning their residues to zero nests them and attains that lower bound on every section. Compress one prime at a time.

Let h₀ be the Haar union of the centered assignment for any countable modulus family. Finite periodic prefixes show that *every* residue assignment has lower natural density at least h₀, with or without activation. Apply the compact rotation theorem to the centered assignment: a coherent translate attains h₀ as an actual natural density, with every prefix below h₀. Hence the minimum possible lower density equals the minimum attainable exact natural density, with an initial-prefix certificate. This conclusion does not say that the ordinary centered integer union itself has density.

The statement transports every attainable Haar value to a natural value for the same modulus family. No converse is claimed: for example assign residue i to a distinct modulus m_i>i with very small summable reciprocal sum, and the *unactivated* union covers all positive integers even though its Haar union is small.

## Periodic replay

The finite cycle lemma is checked over every binary word through period 14; the inverse-limit argument supplies compatibility, not an enumeration of profinite shifts.

~~~js
function hasGoodRotation(bits){
 const h=bits.reduce((x,y)=>x+y,0),L=bits.length;
 let sum=0,best=0,k=0;
 for(let i=0;i<L;i++){sum+=L*bits[i]-h;if(sum>best){best=sum;k=i+1;}}
 sum=0;
 for(let i=0;i<3*L;i++){sum+=L*bits[(i+k)%L]-h;if(sum>0)throw Error("prefix overshoot");}
}
let runs=0;
for(let L=1;L<=14;L++)for(let m=0;m<2**L;m++){hasGoodRotation(Array.from({length:L},(_,j)=>m>>j&1));runs++;}
console.log(runs);
~~~
