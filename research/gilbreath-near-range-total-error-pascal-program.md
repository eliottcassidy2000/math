# Total near-range error: a two-flank Pascal program

For a real input word of length d+1, let m,M be its minimum and maximum, A its apex under absolute adjacent differences, and δ=M−m−A. The [sharp pointwise result](https://github.com/eliottcassidy2000/abstract-structures/blob/ea1df68c3d7a9528b4ba9e2cbddc684b353acaa9/abstract-concepts/gilbreath-near-range-stability-exponential-sharp-base.md#exact-constant-the-central-pascal-coefficient) bounds each entry's distance to {m,M}. For the *sum* of these distances the following quadratic-size Pascal program gives a sharper bound. Its output is exactly binom(d,floor(d/2)) for every **checked** depth 3≤d≤250, where the bound is attained by a staircase. This note does not prove that the program always outputs that central coefficient.

## Keep both flanks of the same marked path

Normalize to [0,R], R=M−m, and use the marked high path and the two prefix-sum flank bounds in the pointwise proof. The larger parent of a marked height R−H has height R−H', and the smaller parent is H−H'. A step growing the right flank (an L step) applies strict prefix sums, adds a constant H−H' at each right site, and applies inclusive prefix sums plus H' to the left flank. A step R interchanges the flanks. Each vector is ordered away from the mark. The high mark itself has terminal error at most the unspent deficit.

These bounds are nonnegative-linear in the successive spends and the terminal unspent remainder, whose sum is δ. It suffices to trace a single unit of δ, all spent at one step or not spent at all. Before its spending step, a move L injects a unit constant onto the left (non-growing) flank, and a move R onto the right (non-growing) flank. At the spending step it injects into the growing flank only. Afterward there are no further unit injections.

Let l,r be the numbers of L and R steps already taken. The total final contribution from one L injection before spending is binom(d−1−l,r−1), and from R it is binom(d−1−r,l−1); zero-width flanks contribute zero. At an L spend it is binom(d−r,l), and at an R spend it is binom(d−l,r). To see the formulas, use the pointwise proof's generating-function multiplies z/(1−z) (growing flank) and 1/(1−z) (stationary flank). A unit constant adds 1/(1−z). Multiply by one more 1/(1−z) to sum the final coefficients, then extract at the last flank index. Each grow step shifts the current length and the polynomial by the same one site, so later path choices cancel from the binomial indices.

## Dynamic bound and checks

Let P(l,r) be the largest sum of these pre-spend contributions over paths to (l,r), with P(0,0)=0. Compute
```
P(l,r) = max(
 P(l−1,r) + binom(d−l,r−1),
 P(l,r−1) + binom(d−r,l−1)
),
```
omitting missing predecessors and using zero for binomials outside their rows. Over l+r<d also test P(l,r)+binom(d−r,l) and P(l,r)+binom(d−l,r), which spend the unit next. Over l+r=d test P(l,r)+1, allowing the mark to retain the unspent unit. The maximum B_d of all these tests bounds the original total error by B_d δ. Keeping one path in this program prevents paying both flanks the same unrestricted spending budget.

Conversely, for d≥3 take (R,binom(0,j),…,binom(d−1,j)), with j+1 a middle index in row d and j≥1 (take j=1 at d=3). Use R more than twice the largest tail value. The marked boundary spends exactly one, and the total endpoint error is sum_i binom(i,j)=binom(d,j+1). Thus the checked upper coefficients are sharp at the stated depths. At depth 2 only one original entry can be away from both extremes; the sharp total factor is 1. At depth 1 it is 0.

The program is a certificate for any chosen depth, with O(d²) integer arithmetic after building Pascal's table, not an all-depth evaluation theorem. It controls a deterministic stability margin, not the prime-2 leading wall.

```js
const MAX=250,B=[[1n]];
for(let n=1;n<=MAX;n++)
 B.push(Array.from({length:n+1},(_,j)=>(B[n-1][j-1]??0n)+(B[n-1][j]??0n)));
const b=(n,k)=>B[n]?.[k]??0n;
for(let d=1;d<=MAX;d++){
 let m=0n,P=Array.from({length:d+1},()=>Array(d+1).fill(0n));
 for(let l=0;l<=d;l++)for(let r=0;l+r<=d;r++){
  let x=l?P[l-1][r]+b(d-l,r-1):0n,y=r?P[l][r-1]+b(d-r,l-1):0n;
  let p=P[l][r]=x>y?x:y;
  for(let z of (l+r===d?[p+1n]:[p+b(d-r,l),p+b(d-l,r)]))if(z>m)m=z;
 }
 if(m!==b(d,d>>1))throw Error([d,m,b(d,d>>1)].join(" "));
}
```

## Subsequent all-depth evaluation

[Littlewood proved the central value at every depth](https://github.com/eliottcassidy2000/math/blob/bb47d2157a0328730b8856cae330ed680127279c/research/littlewood-gilbreath-sharp-total-near-range-all-depths.md) using a supersolution for the two-flank recurrence: take the clipped binomial rank budget and subtract the larger of the two available flank spends. Thus the finite range in this note is the scope of its original replay only, not a current restriction of the theorem.
