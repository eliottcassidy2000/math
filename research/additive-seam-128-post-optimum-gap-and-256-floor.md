# The 128-row seam jumps from 960 to at least 972

The [exact unrestricted 128-row theorem](https://github.com/eliottcassidy2000/math/blob/cbe82d09d65583983f7c21ef8d6495adb5d7168e/research/additive-seam-128-exact-960-direction-fiber-clique-caps.md) gives 960 and classifies every optimum as eight parallel affine fibers. The next possible value is **at least 972**. If any 64-row half is optimal, a nonoptimal 128-row assignment actually costs at least **976**. This raises the unrestricted 256-row bracket to **3912–3968**. It does not assert either new lower endpoint is attained.

## Without an optimal 64-half: refine the exterior Turán step

Use the direction-pair graph and common-neighbor caps of the exact theorem. If E≤970 and every half is nonoptimal then m≤E−928≤42 in every direction, and some direction has m≥8. The same four edge-count inequalities as there exclude 9≤m≤42; the smallest lower bound in that range is 990. Thus m=8, leaving 56 good fibers. At this m, all clique branches except clique number seven give a bound exceeding 970. In the seven-clique branch the cut to the 49 outside fibers already loses at least 105 edges. The exterior thus has at most (970−456)/2−105=152 missing pairs. It is K₈-free with Turán deficit at most five over the balanced seven-partite missing count of 147.

By [Brouwer's sharp nonpartite bound](https://ir.cwi.nl/pub/6791) (also [Kang–Pikhurko](https://opikhurko.warwick.ac.uk/E/KangPikhurko05ms.pdf)), a non-seven-partite K₈-free graph on 49 vertices would lose at least six extra pairs. So the exterior is seven-partite. Each part has size at least five: a part of size at most four would already force at least binom(4,2)+D₆(45)=153 missing pairs. If a part has size exactly five, its internal count lower bound is binom(5,2)+D₆(44)=150, hence there are at most two missing cross-edges. Otherwise every part has size at least six and there are at most five missing cross-edges.

Choose three fibers in one part. For each missing crossing delete one endpoint outside that chosen part (if both are outside, choose either). Every other part remains nonempty by the preceding size and budget checks. One representative from each of the six other parts then gives a clean six-fiber clique with at least three common neighbors, violating the cap of two. This rules out E≤970 without a rigid half.

## With an optimal 64-half: exact cross minimum forces the whole optimum

As in the [join calculation](additive-seam-64-all-minimizers-three-bit-pullbacks.md), normalize the known half H to its three-bit finite-field reference. Let F_a be its eight fibers, now of size eight. For row x on the opposite side with reference label a, its cross-error word is b+δ_a+A_x; b is shared and A_x is an affine word on H. The eight minimum distances d_a to affine words satisfy d_a+d_b≥16 for distinct labels and all have the same parity (their representatives differ by even-weight words). Hence their sum is at least 64; if larger it is at least 66, and the crossing cost is at least 528 because every label occurs eight times. If the sum is 64 then every d_a=8. Any row not attaining its minimum costs at least 24, because nonidentical affine words are at distance ≥32. Thus the cross count is either 512 or at least 528.

At 512 all rows attain their distances. Normalize b by a nearest affine word at one label. Then |b|≤16. If |b|<16, every b+δ_a has weight <24 so its correction must be the zero affine word, and distance eight for all a forces b=0. If |b|=16, every touched fiber has to be contained entirely in b, by the same strict inequality; hence b=δ_u+δ_v for two distinct full fibers. With c=u+v, its correction A_a is zero for a=u,v, and otherwise is the indicator of the four-fiber plane with labels u,v,a,a+c. All corrections are unique. This gives the matching cross label a+c.

We check explicitly that reaching 512 forces the opposite comparisons to remain the optimal reference, without assuming they already are optimal. The cross affine word's linear coefficient is exactly the deviation of the row's covector restricted to H; a common change of affine coordinates cancels between rows. For two untouched labels a,b, the correction to their comparison is A_a(b)+A_b(a) because A_a(a)=A_b(b)=1. The two terms are equal: each holds precisely when a and b have the same image in F₂³/〈c〉. If one label is u or v, it lies in the other correction's affine plane along with that other label, so the linear deviation on their difference is zero. If both are touched, or if b after normalization is zero, there is no correction at all. Equal labels also retain their original internal failures. Thus the opposite half is optimal and the join gives E=960. If the cross total is ≥528, both half totals are ≥224, giving E≥976 as claimed.

## Consequence at 256 rows

If one affine 128-half is optimal, its eight-fiber mask forces at least 2048 crossing errors by the [generic rigid-half bound](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md), hence at least 960+2048+960=3968. Otherwise all 510 halves have at least 972 errors, so incidence gives 127E≥510·972, hence E≥3904.

For the arithmetic filter let b(n) be the combined count in the two affine halves of nonzero normal n. Set e_n=(b(n)−1944)/2. Every half count is even, so these are nonnegative integers with sum A=(127E−255·1944)/2. For direction d, let m_d be its error count and W(d)=∑_(n·d=1)e_n. Fourier inversion of the parallel-half read gives
`m_d=E−3888−W(d)/32`
for d≠0, and directional parity is the single linear bit L(d)=(∑_x f(x))(d) because the direction pairs partition rows. Therefore W(d)≡32L(d) mod 64 for all d. Use e_n copies of nonzero columns n, adding 32 copies of the nonzero normal of L if necessary. This is a full-length 64-divisible binary code of length A or A+32. The effective-length theorem of [Kiermaier–Kurz](https://arxiv.org/abs/1707.00650) requires the length to lie in the nonnegative semigroup generated by 64,96,112,120,124,126,127. At E=3904,3906,3908,3910 the possible lengths are (44,76),(171,203),(298,330),(425,457), all excluded by the exact recurrence below. E is even, so the lower bound is 3912. The inverse/trace eight-fiber construction has 8·binom(32,2)=3968 errors.

The join reset is the geometric part, directional parity is the code input, and the A203069 exact finite-frontier analogy is not needed for the lower bound.

### Exact replay

```js
const assert=b=>{if(!b)throw Error('failed')};
const C=x=>x*(x-1)/2,D=(n,r)=>{const d=Math.floor(n/r),k=n%r;return (r-k)*C(d)+k*C(d+1);};
let min=Infinity;
for(let m=9;m<=42;m++){
 const g=64-m,L=[D(g,5),2*(g-6)-18+D(g-6,6),3*(g-7)-42+D(g-7,7),3*(g-8)+D(g-8,8)];
 min=Math.min(min,m*(65-m)+2*Math.min(...L));
}
assert(min===990&&456+2*266>970&&456+2*264>970&&D(49,7)===147);
assert(C(4)+D(45,6)===153&&C(5)+D(44,6)===150);
const basis=[64,96,112,120,124,126,127],allowed=[true];
for(let n=1;n<=600;n++)allowed[n]=basis.some(d=>n>=d&&allowed[n-d]);
const bad=[];for(let m=3904;m<=3910;m+=2){const a=(127*m-255*1944)/2;assert(!allowed[a]&&!allowed[a+32]);bad.push([a,a+32]);}
assert(127*3903<510*972&&8*C(32)===3968);
console.log({minimumOverLargerDirections:min,forbiddenLengths:bad});
```
