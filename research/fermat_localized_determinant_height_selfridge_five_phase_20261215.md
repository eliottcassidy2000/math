# Two exact costs of exponent gluing: determinant height and Selfridge's five registers

**Status.** Local arithmetic and finite clock theorems. No Sierpiński minimality, Gilbreath conjecture, or absolute-shtuka construction is claimed. The goal is to isolate quantitative data an absolute gluing theory cannot discard.

## 1. The 3–5–7 repair has unbounded cost under stronger marks

Orient a triangle and put residue signs +,+,− on its three edges, now modulo 3^a, 5^b, 7^c, respectively. Work over Z[1/2]. For a determinant register ±2^x at each vertex let H be the span max x−min x, invariant under common scaling. On a triangle this is the largest absolute edge exponent. The least possible normalized maximum absolute vertex exponent is ceil(H/2), after shifting all vertices by the same integer. For rational determinants the corresponding absolute logarithmic height is |x| log 2.

Set A=3^(a−1), B=2·5^(b−1), C=3·7^(c−1). If C≥AB, then the exact minimum span is **AB=2·3^(a−1)·5^(b−1)**. This is a determinant-only statement; whenever the local forest + SL lifting hypotheses of the supplied overlap model hold, the determinant part of any successful lift pays this cost. No matching upper bound for heights of all matrix entries is asserted.

The orders of 2 modulo 3^a,5^b,7^c are 2A,2B,C. The first three initial orders are 2,4,3; their starting powers minus 1 are 3,15,7, with respective valuation one. Binomial lifting increases each period by its prime at every level. Modulo 7^c the order is odd, so the negative sign on the third edge must come from the vertex signs; its exponent is a multiple of C. On edges 1 and 2 the exponent is A times an integer u or B times an integer v. Its parity corrects the corresponding sign by u or v modulo 2 because 2^A and 2^B are the respective negative units. Cycle sign consistency is exactly u+v odd. If span <AB≤C, the third exponent must vanish; hence the first two are opposite multiples of AB, since gcd(A,B)=1, and cannot vanish together. Conversely choose exponents (AB,−AB,0): u=B is even and v=−A is odd. The resulting determinant ratios are (2^AB,−2^(−AB),−1); they have the marked residues and product 1. For a=b=c=1 the minimum span is 2, realized by (4,−1/4,−1); this improves the span 3 of the supplied valid repair. With a=b=n and c chosen so 3·7^(c−1)≥2·15^(n−1), the exact exponential cost is 2·15^(n−1). Signs and number of edges have not changed.

### Fermat boundary: a height bound from bit charts, not the graph diameter

For one edge prime F_j=2^(2^j)+1 among the five known Fermat primes (j=0,...,4), ord_(F_j)(2)=2^(j+1) and 2^(2^j)=−1. In a graph with one such prime per edge and prescribed ± marks, use vertex sign a_v and bits b_(v,i) of x_v modulo 32. An edge uv of level j requires equal bits at all i<j and the equation
`a_u+a_v+b_(u,j)+b_(v,j)=mark(uv)` over F₂,
with mark 1 negative. The equality of lower bits removes all borrow into level j. This is an exact linear system, even on graphs with loops or parallel edges. Compute connected components of edges with levels >i to identify the bit-i variables before solving. Whenever the system is soluble, representative exponents in [0,31] give uniform span ≤31 independent of the graph size, and the exact span is the smallest common interval of integer representatives allowing a solution. A common global exponent translation allows the interval to start at 0. This bound is for squarefree one-prime edge marks; it does not survive the prime-power extension demonstrated above. The bit representation is a digit budget, not an estimate for full matrix height.

## 2. Selfridge's cover is five simultaneous phase registers, not one

The [Selfridge certificate](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/INTEGERS/papers/i61/i61.pdf) for 78,557 marks one exponent class n=r mod d in each of seven channels:
`(p,d,r)=(3,2,0),(5,4,1),(7,3,1),(13,12,11),(19,18,15),(37,36,27),(73,9,3)`.
It covers every exponent. The **reverse** question asks for the fewest fixed times whose marked lists touch every channel: combine rows with one actual exponent exactly when their congruences are CRT-compatible. This is the coloring number of their incompatibility graph, not the period of the cover.

The five rows 7,13,19,37,73 form a clique: for every pair the residue difference fails divisibility by the gcd of the periods. Thus five registers are necessary. The times {27,28,30,33,35} modulo 36 hit all seven: respectively the sets {37}, {3,7}, {3,73}, {5,19}, {13}. The minimum cyclic span of any hitting set is **8**, even if more registers are allowed. The 37-channel forces 27. An arc of span ≤7 must contain 27, one of {23,35} for 13, and one of {21,30} for 73. The 35 choice is already distance 8; with 23, the 30 choice would span 7 but leaves both 19-times 15 and 33 out. With 23 and 21, adding either 15 or 33 for 19 spans at least 8 (in fact at least 12 for 33 and 12 to include 27 if 15 is used). Thus span 8 is sharp. The graph coloring equivalence follows from the generalized CRT: a subfamily has a common phase iff all pairs are compatible.

## 3. Five Fermat primes: a different sharp obstruction of size one

For any fixed k not divisible by any F_j, each Fermat divisor can cover at most one class modulo 2^(j+1). On the width-32 exponent clock the five channel capacities are 16,8,4,2,1. Their union is therefore at most 31 of 32, and equality forces disjointness. Successive complements then form one nested binary path: after j+1 classes, only one class modulo 2^(j+1) is left. Consequently every extremal five-channel schedule is a rotation of
`n≡0 (2),1 (4),3 (8),7 (16),15 (32)`,
with hole 31 modulo 32.

For this representative, multiplication by 2 gives 2·2^n≡−1 in the appropriate F_j channel. The CRT modulus ∏F_j=2^32−1. The 32 rotated schedules give k congruent to the 32 powers of 2 modulo 2^32−1. Among positive odd k>1 the smallest which attains 31 covered phases is **2^32+1=4,294,967,297**, the next Fermat number (not prime). The least odd k=1 also attains 31, but hitting a small divisor there need not certify a proper divisor. For 78,557 itself only 3 and 5 fire among the five Fermat channels: the check below tests even the three highest orders. Thus the odd part of the Selfridge clock is not supplied by those larger Fermat primes, and the two exact “fives” are distinct invariants.

On the degree-two Moore axis, C_(F_j) has diameter (F_j−1)/2. All nonzero displacements give individual Hamilton step cycles. Multiplying step labels by 2, rather than asserting an automorphism of a fixed labeled cycle, rotates the step family. It has period 2^(j+1) on signed displacements and 2^j on unoriented pairs {±a}, by the same negative-unit calculation. This is why the Fermat bit height and the odd polygons share an exponent scale. It does not turn a degree-two cycle into a degree-three Moore example.

## 4. What transfers to the 35-lane chart, and what does not

The actual [35-lane proof](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) spends 35 independent lane parities, 16 disjoint raw labels per lane, to certify 35 paid drivers in the free-input model. On the Selfridge phase space a different exact 35 occurs: the zero-sum subspace of F₂^36 has dimension 35. Relative to phase 0 it has basis e_j+e_0, j=1,...,35. On the width-36 Rule 90 ring the same space splits as dimensions **35=3+32**, not 35 persistent directions. Indeed F₂[X]/(X^36−1) has an (X−1)^4 primary block and a complementary block of degree 32; evaluation at X=1 removes one direction from the former. The Rule 90 multiplier X+X^−1 acts nilpotently on that block and invertibly on the complement; the [actual impulse preperiod and period](https://github.com/eliottcassidy2000/math/blob/main/research/sierpinski_78557_rule90_width36_clock_20261213.md) are 2 and 28. Thus an anchored 36-phase polygon and the 35 returned bits have an isomorphism only after freely choosing a basis; their time orbits and information guarantees do not match. The simplex chart has the separate cardinality 35=binom(7,3)=1+3+6+10+15. In the Boolean lattice on seven addresses, the submask transform restricted to exactly weight three is the identity; nontrivial interactions cross ranks. So the simplex slice is good for naming coordinates, not implementing the Pascal observer.

The [Zeckendorf–Ferrers carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) supplies the general design principle: keep the cost of the chosen integral representatives in addition to the finite return classes. Its irrational phase distribution and carry cocycle are not the binary Fermat switch. Here one can draw the exponent gaps as a Ferrers diagram after sorting the vertex registers; the width is the gauge-invariant height above, while the finite classes still do not determine the width. A genuine global comparison would have to charge the auxiliary-prime cost and the Archimedean degree on the same lift, not infer those costs from successful finite gluing.

## Short replay

```js
const rows=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const clique=rows.filter(([p])=>[7,13,19,37,73].includes(p));
if(!clique.every(([,d,r],i)=>clique.slice(i+1).every(([,e,s])=>(r-s)%gcd(d,e)!==0)))throw Error("clique");
const mask=n=>rows.reduce((m,[p,d,r],i)=>{
 const hit=n%d===r;if(hit!==((78557n*2n**BigInt(n)+1n)%BigInt(p)===0n))throw Error("divisor");
 return m|(+hit<<i);
},0);
if(!Array.from({length:36},(_,n)=>mask(n)).every(Boolean))throw Error("cover");
if([27,28,30,33,35].reduce((m,n)=>m|mask(n),0)!==127)throw Error("five");
for(let a=0;a<36;a++)if(Array.from({length:8},(_,i)=>(a+i)%36).reduce((m,n)=>m|mask(n),0)===127)throw Error("span seven");
const fermat=[3,5,17,257,65537];
for(let n=0;n<32;n++)if(fermat.some(p=>(4294967297n*2n**BigInt(n)+1n)%BigInt(p)===0n)!==(n!==31))throw Error("Fermat");
for(let j=2;j<5;j++)for(let n=0;n<2**(j+1);n++)if((78557n*2n**BigInt(n)+1n)%BigInt(fermat[j])===0n)throw Error("unexpected mark");
```
