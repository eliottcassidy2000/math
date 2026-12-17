# The quaternion tetrahedron’s defect leaves one clean digit, then disappears

[Hardy’s fixed-precision census](https://github.com/eliottcassidy2000/math/blob/af13f7d01d76af92d39c28d0ca0a0688b8508136/research/hardy-tournament-exterior-face-dyadic-connecting-cutoff.md) and [Riemann’s good integral homology](https://github.com/eliottcassidy2000/math/blob/f6ec31662f37dbdb2f76acd1b9241ec38d28d787/research/dyadic-invariant-face-good-homology-and-mod-four-cycle-birth.md) distinguish a tetrahedral last digit surviving the boundary and lifting as a last digit. Here we compute the image of the **actual reduction map**. For Q8 an extra good-coordinate class survives one reduction at every precision but not two. This occurs on the full invariant exterior complex, not Hardy’s selected projective-plane filling.

Let M_a be invariant chains modulo 2^a, and I integral invariant chains. In even cardinality k for a regular 2-group, write a cycle at precision r as a good vector x and bad coefficients 2^(r−1)b, with b binary. In good target coordinates the cycle equation is D x+2^(r−1)Yb=0 mod 2^r. Put D in 2-adic Smith form, with nonzero pivots units times 2^e, and transform Y along with the rows. This gives two conclusions distinct from the fixed-precision count:
1. For any r>a, the reduction has no bad coordinate at all. After subtracting the reduced integral cycles, only the pivot coordinates of x can still be seen.
2. In a pivot row, its coordinate is divisible by 2^max(0,r−1−e). Thus by r≥a+1+max e every reduction class is the reduction of an integral cycle. If there are no bad bits at the source one can replace r−1 by r. In even degrees all incoming boundaries are good integral boundaries reduced modulo 2^a (odd faces have trivial stabilizer), so nonintegral reductions found in the pivot coordinates cannot be killed by changing the boundary representative.

This also gives the full intermediate formula: when r−1≥e the coordinate is forced to the scaled parity of the transformed Yb modulo 2^(r−e); for e≥r the row instead constrains that parity and the coordinate is arbitrary. Zero rows always constrain that parity and leave integral kernel coordinates free. The finite Smith exponent bound in Hardy’s note therefore controls the *reduction-image* stabilization as well as the fixed-precision census.

## Exact Q8 and D8 comparison in cardinality four

For Q8, the exponents of D are (0,0,0,1). In the signed good basis, ordered as 0124,0134,0234,1234,0145,0245,1245,1345, take
```
x = (3,2,1,0,1,0,0,0),   b = (1,1,1).
```
The orbit order is the least bit mask in its orbit, with the usual signed sum normalized at its representative. The target three-face representatives are 012,014,024,124,034,134,234. Direct boundary gives
```
Dx/2 = (−3,2,−1,2,−2,1,0),  Dx+2Yb=0 mod 4.
```
Scale this witness by 2^(a−1). It is a cycle mod 2^(a+1), and reduces to the good vector 2^(a−1)x mod 2^a. The binary row functional adding target coordinates 014, 024 and 034 annihilates every column of D mod 2, but is odd on Dx/2. Therefore the good reduction is not the reduction of an integral cycle: if it were, dividing the boundary of the difference by 2^a would put Dx/2 in the integral image modulo 2. This is also the precise one-bit pressure-like read (a boundary divided by its known precision), not an unmarked sign of the orbit list.

The lone pivot of valuation one means there is room for at most one such bit under a one-step reduction, and none after two reductions. Since H4(I)=Z/2 in Q8 and embeds after tensor with Z/2^a (incoming boundaries are all good), the one-step image has order 4 and the two-step image order 2, at every a≥1. The classes are represented by actual order-two chains for the extra generator, so the first image is Z/2 × Z/2. In D8 the outgoing pivots are all units, so the image is already the integral shelf on the first reduction. This is different from a compatible ±1 projective pressure loop: both of those marked scalar sequences persist under all reductions.

Archive side draws: [Berggren address versus tournament norm](https://github.com/eliottcassidy2000/math/commit/7753cddad9fa191984abba0e8a6b83b7666cc0c1), [Kelvin-style domino collision transfer](https://github.com/eliottcassidy2000/math/commit/7ae807061cfa7f50415e3ef171db7ed20fe582cd), [McKay/Fano/Golay coding notes](https://github.com/eliottcassidy2000/math/commit/eaad1ba816c75d9b7e173a196e0fb7edc8f614e8). They distinguish a position that can be recognized, a position that can be lifted, and exact cancellation of a binary syndrome. This finite result does not construct a global arithmetic frame or a physical isothermal net.

## Small independent check
Append the following to Hardy’s orbit/Smith replay before its last reporting loop.
```js
const {K,block}=data(true), A=block(4,false), Y=block(4,true);
const x=[3,2,1,0,1,0,0,0];
const d=A.map(r=>r.reduce((s,v,j)=>s+v*x[j],0));
const y=Y.map(r=>r.reduce((s,v)=>s+v,0));
if(d.some((w,j)=>(w+2*y[j])%4!==0))throw Error("mod-four cycle");
const tests=[1,2,4];
if(A[0].some((_,j)=>tests.reduce((s,i)=>s+A[i][j],0)%2))throw Error("test not annihilator");
if(!(tests.reduce((s,i)=>s+d[i]/2,0)%2))throw Error("integrally realizable");
if([1,2,3,4,5].map(a=>size(A,a)).join()!=="3,7,11,15,19")throw Error("pivot pattern");
```
