# Which staggered interval pools retain a Gilbreath wall bit?

Consider any nonnegative integer tape and its adjacent absolute-difference evolution a^(d). The results below are exact for arbitrary tapes, **not** claims that a blind tape is realized by consecutive primes or that an anchored failure exists.

Let the defect reported on an interval [i,i+ell] at depth d be
```
    Q(d,i,ell) = 2 sum a_j^(d) − sum |a_(j+1)^(d)−a_j^(d)|
               = a_i^(d)+a_(i+ell)^(d) + 2 sum min(a_j^(d),a_(j+1)^(d)).
```
Use the first sum on the whole interval and the second and last sums on its internal edges. The full report separates an integer overlap term from an endpoint contribution. For the wall bit, its **parity** is exactly the XOR of the two endpoints. This is the invariant a pooling rule has to keep. This follows the named-read approach in [the late-sign Gilbreath archive](gilbreath-width45-late-local-signs-free.md) and [the fixed-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md).

## Exact multi-depth criterion

Choose finitely many interval templates (d_j,ell_j), ell_j>0, and suppose all their nonnegative translates are available as parity reads (or simply the finite translates a decoder uses). Put
```
    g = gcd_j oddpart(ell_j),     v = min_j (d_j + 2^v2(ell_j)).
```
Then the bit a_0^(T) mod 2 can be recovered from these parity reads for **every** input tape if and only if g=1 and T≥v. Whenever possible, finitely many XORs suffice, and a polynomial Euclidean algorithm explicitly finds them.

To prove it, let z denote the shift on the top parity tape. Since absolute differences reduce mod 2 to addition, the depth-d endpoint at site i is represented by z^i(1+z)^d. Thus all translates of one interval type generate the polynomial ideal of (1+z)^d(1+z^ell) in F_2[z]. The desired bit is (1+z)^T; membership is exactly divisibility by the gcd of those template polynomials. The multiplicity at z=1 is v by the Frobenius identity; all their shared roots other than 1 are precisely the nontrivial g-th roots of unity. This proves sufficiency without invoking backward shifts beyond the left edge of the tape.

There are actual blind binary tapes whenever the criterion fails:
- If T<v, take top bits binomial(i,T) mod 2. Forward application of 1+z lowers the binomial index by one, so the requested wall is 1, while all read parities are zero.
- If g>1, work on a tape of odd period g. Every template spans a multiple of g, so it reads zero at every translate and depth. On the even-weight subspace of this period, 1+z is invertible (its only full-space kernel is the constant tape, whose nonzero member has odd weight). Choose the depth-T tape to have even weight and entry 1 at 0, then invert T times.

Both examples can be lifted to positive integer inputs by taking C plus each binary entry, for any fixed positive even C. They rule out even a nonlinear decoder **of the read parities**, but do not rule out using the full integers Q.

Example: with same-row spans 6 and 10, the first available wall bit is two rows deeper. The three staggered reads on intervals [0,6], [6,12], [2,12] XOR to the bit at the left edge two rows later. Every span divisible by 3, at arbitrary depths, leaves a period-three blind direction.

## Finite footprints, missing reads, and what cannot be thrown away

At one fixed depth, put an edge between the two endpoints of every recorded interval. Within each component, all pairwise parity differences are recoverable, while an unanchored component may be complemented. In particular an anchor and a target must be connected. More strongly, arbitrary e erased intervals and f wrong interval parities can be tolerated for that target XOR exactly when its two named endpoints have minimum cut at least e+2f+1. Indeed the difference between two possible input labelings is the indicator of a vertex set. The readings that change form its cut, so this is precisely the minimum Hamming distance between different answers. Equivalently, vote along edge-disjoint routes.

For two spans 0<a≤b with g=gcd(a,b)<a, all their translates in a finite row of N sites suffice to link every pair in each residue class modulo g once N≥a+b−g, sharply. This is the [Fine–Wilf threshold](https://doi.org/10.1090/S0002-9939-1965-0174934-9) for recovering all the residue-class contrasts. Direct graph proof: contract length-a edges. On the a residues, the b-edges come from the first N−b start residues, capped at a. Full b-edges give cycles within each g-class. At the threshold the missing g start residues occupy distinct classes, so each cycle remains connected. One site below, g+1 consecutive starts are missing and one class loses two, making it disconnected. In particular a specific contrast can require fewer sites than this uniform threshold.

Finally, **the actual integer overlap terms alone are insufficient**, even if all intervals and depths are supplied: compare the positive top tape (C,C,C,...) to (C+1,C,C,...). Their minima on every top edge coincide. Thereafter the first tape is all zero, while the second has one leftmost 1 and zeros elsewhere, still with exactly the same minima on every edge. The wall bits differ at every positive depth. Thus keep a parity bit from the endpoint part, or use an independently justified anchor; do not simply divide out the 2 and pool the overlap sums.

## A mod-four collision, and the consecutive-prime check

Periodically repeat the tape `10100010000000` and compare it to its shift by seven. The depth-one wall bits differ, but all Q(d,i,7) agree modulo four. Here is an exact check of the whole 16-row orbit:
~~~js
const first=[..."10100010000000"].map(Number);
let a=first,depth=0;
function Q(i){
 let v=0;
 for(let j=0;j<=7;j++)v+=2*a[(i+j)%14];
 for(let j=0;j<7;j++)v-=a[(i+j)%14]^a[(i+j+1)%14];
 return v;
}
do{
 for(let i=0;i<14;i++)if((Q(i)-Q(i+7))%4)throw Error([depth,i]);
 a=a.map((v,i)=>v^a[(i+1)%14]);
 if(++depth>16)throw Error("orbit");
}while(a.join("")!==first.join(""));
if(depth!==16)throw Error(depth);
~~~
The same pair agrees for every span that is an odd multiple of seven, because concatenating an odd number of seven-edge reports incurs an even number of join corrections whose signed differences cancel pairwise. Full integer reads need not coincide. There is also an [actual consecutive-prime collision for all 28 fitting width-seven mod-four reads](https://github.com/eliottcassidy2000/math/blob/397278399eb1c6ae947e3e902adad27b611e5dd7/research/gilbreath-width-seven-mod-four-actual-prime-window-collision.md). This is separate from [the oriented whole-prefix certificate](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md).
