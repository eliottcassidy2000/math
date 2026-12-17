# Frobenius probe fibers: exact Gram and recursive multiplication

This is a finite reduction/physical probe question starting with [Hadamard's Fano result](https://github.com/eliottcassidy2000/math/blob/388c768ba3d7e01a47d97fbdcc97d38080f26745/research/shtuka-rank-two-frobenius-probes-fano-complement-budget.md) and [Euler's eight-probe F9 example](https://github.com/eliottcassidy2000/math/blob/ee64c3b86abe62632974bdfe07d4da5145f2a485/research/shtuka-rank-two-frobenius-probes-over-f9.md). It is distinct from [subdividing an overlap face while pulling back its coefficients](https://github.com/eliottcassidy2000/math/blob/47f187539e5ee74aabf29e99d3bb46135670adee/research/marked-face-subdivision-exact-overlap-and-height.md): in the present recursion we actually tensor probe banks and create independent coordinates.

## Every quadratic field extension: a fully marked permutation-block design

Over F_(q²), identify a genuine rank-two probe with a projective line L and an input with a point x, as in the Fano argument. A probe tests the indicator of the symmetric difference L△bar(L). Moving input points are paired under Frobenius, and moving probe lines are paired by the dual Frobenius action. The rational line l through x and bar(x) holds t=(q²−q)/2 moving pairs. The rational center c=L∩bar(L) has t moving probe pairs. Both index sets have n=vt entries, v=q²+q+1.

* If c is on l, the entire (c,l) block is zero.
* Otherwise it is a **permutation matrix** of size t. For a given pair {x,bar(x)} in l, the line cx and its conjugate are the unique probe pair centered at c that detects it.

Thus exactly at q=2 does the rational center/line reduction lose no within-fiber mark. For arbitrary q the Frobenius comparison matrix B has row and column sums q² and its row Gram is
```
BB^t = q² I + 2(J − G),
G = block-diagonal matrix with J_t on each rational-line fiber.
```
Indeed two different pairs in the same rational line have no shared detecting probe. For x and y on different rational lines, the lines xy and x bar(y) are both nonrational, and their conjugate pairs are distinct (otherwise a common line would contain x and bar(x), or y and bar(y)). They give exactly two common probes. The dual calculation is identical.

On constants, fiber-constant zero-sum vectors, and within-fiber zero-sum vectors, the eigenvalues are respectively q⁴, q, q². Their multiplicities are 1, v−1, n−v. Consequently |det B|=q^(2+(v−1)/2+n−v), a pure residue-characteristic power. There is no integral torsion away from that prime, but the real Gram alone need not recover the base-prime Smith factors. For q=3 these are exactly 13 fibers of three, with diagonal nine and off-fiber overlaps two; this explains why the 13-point skeleton alone cannot reproduce Euler's exact budget. At required coverage D=q²h, the incidence lower bound nh is attained uniquely by h probes per conjugate pair, counting multiplicities: equality of the summed bound forces Bw=D1 and B is invertible.

## Fractal tensor experiment: Fano × Fano needs six, not nine

Define a depth-r test on a tuple of moving Fano input pairs. One test is a tuple of physical probe choices, and it detects **only when every component detects**. This is an AND of named local probe results, not an assertion that the product bit is one rank-two query on a larger vector space. The incidence matrix is exactly N^(⊗r), where N is the 7×7 Fano nonincidence matrix. Let τ_r be the least clean-cover number.

For a fixed first input-line label, the suffixes of probes detecting that label must cover every depth-(r−1) input. Summing these necessary τ_(r−1) live suffix probes over all seven first labels gives
```
τ_r ≥ ceil(7 τ_(r−1)/4).
```
At depth two, τ₁=3 gives lower bound 6. The following six coordinates attain it, using the nonzero vectors 1,…,7 in binary and testing the mod-two dot product in each coordinate:
```
(1,1), (2,3), (4,5), (3,2), (5,6), (6,4).
```
A product of two separately minimal banks would take nine. The six rectangles cover all 49 inputs; the directed second-coordinate assignment, not just marginal center counts, makes that work. For arbitrary depth, every row has support 4^r and there are 7^r rows. Greedy covering takes at most ceil((7/4)^r(r log 7+1)) probes: averaging shows the best next column covers at least fraction (4/7)^r of the uncovered rows, and the resulting exponential bound is below one. Volume gives the opposite exponential bound (7/4)^r. Thus the clean budget has exact exponential base 7/4, even though one-scale costs do not multiply.

The **integral** recursive budget is different. For r=1, NN^t=2I+2J, det has absolute value 2⁵, and rank mod two is 3 because N factorizes there as the dot products of all seven nonzero binary 3-vectors. Hence the Smith factors are 1,1,1,2,2,2,4. Unimodular tensor products diagonalize the r-fold bank, and all factors are powers of two so sorting is a Smith ordering. The exact exponent multiplicity polynomial is
```
(3+3z+z²)^r.
```
In particular the worst recovery denominator grows as 2^(2r), despite a completely different covering exponent. Preservation by carrier subdivision and multiplication by independent tensoring must not be identified.

```js
const dot=(a,b)=>[1,2,4].reduce((n,k)=>n^Number(Boolean(a&b&k)),0);
const probes=[[1,1],[2,3],[4,5],[3,2],[5,6],[6,4]];
for(let x=1;x<=7;x++)for(let y=1;y<=7;y++)
 if(!probes.some(([a,b])=>dot(a,x)&&dot(b,y)))throw Error([x,y]);
```

Archive connections: [multi-interval wiring](https://github.com/eliottcassidy2000/math/blob/cda6dcc590d460ed8ecff21836e318464fa5432f/research/gauss-lonely-runner-multi-interval-wired-cokernel.md) (compressed fiber totals omit individual incidences); [same-Gram Pasch trade](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md) (full labels and maps still matter after calculating the Gram); and [physical chess line read differences](https://github.com/eliottcassidy2000/math/blob/56f42db71f0d6d0152c139bdc6f3878e1/research/chess-two-ply-raw-lines-exact-distances-two-three.md) (a jointly wired multi-coordinate query is a different measurement from the individual local queries).
