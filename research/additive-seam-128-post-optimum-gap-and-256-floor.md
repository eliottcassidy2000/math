# The 128-row seam jumps from 960 to at least 976

The [exact unrestricted 128-row theorem](https://github.com/eliottcassidy2000/math/blob/cbe82d09d65583983f7c21ef8d6495adb5d7168e/research/additive-seam-128-exact-960-direction-fiber-clique-caps.md) gives 960 and classifies every optimum as eight parallel affine fibers. The next possible value is **at least 976**. This raises the unrestricted 256-row bracket to **3928–3968**. It does not assert either new lower endpoint is attained.

## Without an optimal 64-half: count both good and bad fiber pairs

Assume E≤974 and every half is nonoptimal. Then m≤E−928≤46 in each direction, and some m≥8. The old four good-fiber inequalities exclude m=9,…,42 (minimum 990 over that range). For m=43,…,46 also count nonclean joins among two **bad** fibers. Such a join is even and costs at least two errors when nonclean, exactly as for two good fibers. In the clean-join graph on bad fibers, choosing one lifted point from each fiber of a clique gives a good row clique, so its clique number is at most sixteen. Thus the generic lower bound becomes
`m(65−m) + 2D₈(64−m) + 2D₁₆(m).`
At m=43,44,45,46 these values are 1058,1036,1012,986, respectively. Only m=8 remains.

At m=8 all original branches except the seven-clique branch already exceed 974. In that branch there are 49 good outside fibers. Apply the *same* common-neighbor caps inside this exterior. If it has a seven-clique, the cut from that clique to its own 42 outsiders loses at least 3·42−42=84 edges, and the latter contribute at least D₇(42)=105, giving at least 189 missing exterior edges. If it has no seven-clique, it instead misses at least D₆(49)=176. Either way the original direction has
`E ≥ 456 + 2(105+176) = 1018,`
a contradiction. Thus E≤974 is impossible with no optimal 64-half.

## With an optimal 64-half: exact cross minimum forces the whole optimum

As in the [join calculation](additive-seam-64-all-minimizers-three-bit-pullbacks.md), normalize the known half H to its three-bit finite-field reference. Let F_a be its eight fibers, now of size eight. For row x on the opposite side with reference label a, its cross-error word is b+δ_a+A_x; b is shared and A_x is an affine word on H. The eight minimum distances d_a to affine words satisfy d_a+d_b≥16 for distinct labels and all have the same parity (their representatives differ by even-weight words). Hence their sum is at least 64; if larger it is at least 66, and the crossing cost is at least 528 because every label occurs eight times. If the sum is 64 then every d_a=8. Any row not attaining its minimum costs at least 24, because nonidentical affine words are at distance ≥32. Thus the cross count is either 512 or at least 528.

At 512 all rows attain their distances. Normalize b by a nearest affine word at one label. Then |b|≤16. If |b|<16, every b+δ_a has weight <24 so its correction must be the zero affine word, and distance eight for all a forces b=0. If |b|=16, every touched fiber has to be contained entirely in b, by the same strict inequality; hence b=δ_u+δ_v for two distinct full fibers. With c=u+v, its correction A_a is zero for a=u,v, and otherwise is the indicator of the four-fiber plane with labels u,v,a,a+c. All corrections are unique. This gives the matching cross label a+c.

We check explicitly that reaching 512 forces the opposite comparisons to remain the optimal reference, without assuming they already are optimal. The cross affine word's linear coefficient is exactly the deviation of the row's covector restricted to H; a common change of affine coordinates cancels between rows. For two untouched labels a,b, the correction to their comparison is A_a(b)+A_b(a) because A_a(a)=A_b(b)=1. The two terms are equal: each holds precisely when a and b have the same image in F₂³/〈c〉. If one label is u or v, it lies in the other correction's affine plane along with that other label, so the linear deviation on their difference is zero. If both are touched, or if b after normalization is zero, there is no correction at all. Equal labels also retain their original internal failures. Thus the opposite half is optimal and the join gives E=960. If the cross total is ≥528, both half totals are ≥224, giving E≥976 as claimed.

## Consequence at 256 rows

If one affine 128-half is optimal, its eight-fiber mask forces at least 2048 crossing errors by the [generic rigid-half bound](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md), hence at least 960+2048+960=3968. Otherwise all 510 halves have at least 976 errors, so incidence gives 127E≥510·976, hence E≥3920.

For the arithmetic filter let b(n) be the combined count in the two affine halves of nonzero normal n. Set e_n=(b(n)−1952)/2. Every half count is even, so these are nonnegative integers with sum A=(127E−255·1952)/2. For direction d, let m_d be its error count and W(d)=∑_(n·d=1)e_n. Fourier inversion of the parallel-half read gives
`m_d=E−3904−W(d)/32`
for d≠0, and directional parity is the single linear bit L(d)=(∑_x f(x))(d) because the direction pairs partition rows. Therefore W(d)≡32L(d) mod 64 for all d. Use e_n copies of nonzero columns n, adding 32 copies of the nonzero normal of L if necessary. This is a full-length 64-divisible binary code of length A or A+32. The effective-length theorem of [Kiermaier–Kurz](https://arxiv.org/abs/1707.00650) requires the length to lie in the nonnegative semigroup generated by 64,96,112,120,124,126,127. At E=3920,3922,3924,3926 the possible lengths are (40,72),(167,199),(294,326),(421,453), all excluded by the exact recurrence below. E is even, so the lower bound is 3928. The inverse/trace eight-fiber construction has 8·binom(32,2)=3968 errors.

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
assert(min===990&&456+2*266>974&&456+2*264>974);
const high=[];for(let m=43;m<=46;m++)high.push(m*(65-m)+2*D(64-m,8)+2*D(m,16));
assert(high.join(',')==='1058,1036,1012,986'&&D(49,6)===176&&D(42,7)===105);
const basis=[64,96,112,120,124,126,127],allowed=[true];
for(let n=1;n<=600;n++)allowed[n]=basis.some(d=>n>=d&&allowed[n-d]);
const bad=[];for(let m=3920;m<=3926;m+=2){const a=(127*m-255*1952)/2;assert(!allowed[a]&&!allowed[a+32]);bad.push([a,a+32]);}
assert(127*3919<510*976&&8*C(32)===3968);
console.log({minimumOverLargerDirections:min,high,forbiddenLengths:bad});
```
