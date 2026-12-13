# The unrestricted 64-row additive seam has exactly 224 errors at optimum

Independent proof context: [Littlewood closed the same bracket by an anchored-group argument](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md). The proof below uses a direction-fiber Turán quotient and an explicit F₈ inverse/trace witness.

**Theorem.** For arbitrary f:F₂⁶→(F₂⁶)*, call xy bad when (f(x)+f(y))(x+y)=0. At least 224 of the unordered pairs are bad, and equality is attained. Thus the former 216–224 bracket closes at **224**. Moreover, every optimizer has a pair of opposite 32-row halves with 48 errors each and exactly 128 cross-errors. The new step is to contract one direction to 32 two-row fibers and use both the polar geometry and the graph of clean fiber pairs.

**Inputs.** The [previous 32-row gap and 64-row bound](https://github.com/eliottcassidy2000/math/blob/ed76e6c3e6a8f4bee3af8f9ee963e300a820901f/research/additive_seam_32_gap_and_64_row_212_bound_20261213/README.md) give: a 32-row affine hyperplane either has the optimum 48 or has at least 52 errors; if one half has 48, the entire 64-row assignment has at least 224. We use only these facts, not the previous endpoint code analysis. The near-Turán step uses [Brouwer's theorem](https://ir.cwi.nl/pub/6791), in the form restated by [Kang and Pikhurko](https://opikhurko.warwick.ac.uk/E/KangPikhurko05ms.pdf): a K_(r+1)-free non-r-partite graph on n≥2r+1 vertices has at most t_r(n)−floor(n/r)+1 edges.

## Quadratic geometry of good cliques

Work in V=X⊕X*, with Q(x,l)=l(x) and its polar form B_Q. A graph vertex x lifts to a_x=(x,f(x)); a pair is good iff Q(a_x+a_y)=1. A good clique of size k, anchored at one lift, has k−1 vectors with Q=1 and every pairwise polar pairing equal to 1. For r such vectors with r even, their Gram matrix is nonsingular. Their quadratic sign sum is
`∑_{j=0}^r binom(r,j)(−1)^(j(j+1)/2).`
At r=12 this is −64, whereas the ambient split form has sign sum +64 (sum first over l). Thus no good clique has 13 vertices, because its 12 anchored vectors would be a basis.

Every good 12-clique has sum of its 12 lifts equal to zero. Indeed its first ten anchored vectors span a nonsingular ten-space with sign sum −32. Its orthogonal complement is two-dimensional and has sign sum −2 by the orthogonal product formula. The only singular vector in that complement is therefore zero. The sum of all eleven anchored vectors is orthogonal to each anchored vector (ten pairings equal to 1) and has Q=11+binom(11,2)=0 in F₂, so it is zero. That sum equals the sum of the twelve original lifts.

## Count on a fixed-direction quotient

Suppose E≤224 and all 126 halves have at least 52 errors. If E<224 the halves necessarily satisfy this condition by the inputs. Fix d≠0 and let m count the bad internal pairs among the 32 fibers {x,x+d}. For each of the 32 normals n with n(d)=1 take the two complementary halves: all d-edges cross, while a pair in any other nonzero direction lies internally in exactly 16 of these parallel pairs of halves. Thus `16(E−m)≥32·104`, so m≤E−208. Since E is even (in the total edge sum each f(x) is paired with the sum of all nonzero directions, which is zero), m≤E−208≤16. Summing m over the 63 directions gives E; counting all halves also gives E≥212. In particular, some m≥4.

For each fiber P write v_P for the sum of its two lifts. The parity of the four cross-error bits between two fibers P,R is B_Q(v_P,v_R). Both v have horizontal component d, so this equals Q(v_P)+Q(v_R). Thus each good-fiber/bad-fiber pair pays at least one error, and every spoiled pair between two good fibers pays at least two. The graph on the 32−m good fibers joins two fibers if all four cross edges are good. It is K₇-free, since a clique of seven fibers would be a good clique of fourteen lifts. Let D₆(s)=binom(s,2)−t₆(s), the number of within-part pairs in a balanced six-partition. Then
`E ≥ m(33−m)+2D₆(32−m).`
For 10≤m≤16 the first term alone is at least 230. At m=4,5,6,7,8,9 the bounds are respectively 220,236,250,262,272,282. Therefore the chosen direction has m=4, E is 220, 222 or 224, and the graph on 28 good fibers has at most 54 missing edges. Turán's minimum missing count is 52. Brouwer at (n,r)=(28,6) implies six-partiteness, since a non-six-partite graph would have at least 55 missing edges. Each part has at least three fibers: a part of size at most two forces at least binom(2,2)+D₅(26)=56 missing edges (and smaller parts cost more). At most two pairs of fibers in different parts are missing.

## Six parts cannot have that many fibers

Any two fibers in the same part have a common clean transversal from the other five parts: delete one endpoint of each of the at most two missing crossings, choosing it outside the current part if the other endpoint is one of the two chosen fibers. All other parts remain nonempty. Each transversal, completed with either chosen fiber, is a good 12-clique. The zero-sum law above forces the two chosen fibers to have equal lift difference. Thus each part i has a well-defined v_i=(d,l_i). For any six-fiber transversal, `∑_i v_i=0`.

These six vectors have rank five. To see this, use lifts a_i from a clean transversal, and put u_i=a_i+a_0 for i=1,...,5. The good comparisons imply B_Q(u_i,v_0)=1, and B_Q(u_i,v_j)=δ_ij for 1≤j≤5: comparison with the twin in fiber i gives 1, and subtracting the comparison with another fiber gives 0 for j≠i. Every linear relation among the v_i therefore has all six coefficients equal, and the all-ones relation indeed holds. The span has horizontal image the one-dimensional span of d, so its vertical kernel is a four-dimensional space of covectors vanishing on d.

For two fibers in one part, use the common transversal again. The horizontal difference of any representatives from those two fibers annihilates the vertical kernel: the lift difference is orthogonal to the five v_j outside that part by the good comparisons to the endpoints of those fibers, and orthogonal to the remaining v_i by their sum relation. In the quotient X/〈d〉, a four-dimensional space of covectors has a one-dimensional annihilator. Fixing one fiber in the part, all others lie in its translate of that line. Every part therefore has at most **two** fibers, a contradiction. This contradicts the assumption that all halves have at least 52 errors when E≤224. Therefore any minimizer has an optimal 48-error half, and [the cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) forces 48 in the complementary half and 128 across. Averaging over all 64-point affine flats also gives error density at least 224/binom(64,2)=1/9 in every higher rank.

## An exact finite-field upper bound

Project X linearly onto F₈ via π. Let I(0)=0 and I(a)=a⁻¹ for a≠0. Use f(x)(z)=Tr_(F₈/F₂)(I(πx)·πz). If the two images are equal the comparison is bad. If precisely one image is zero the comparison is Tr(1)=1. Otherwise r is the ratio of the two distinct images, and the comparison is Tr(r)+Tr(r⁻¹)=1. Indeed the six nonidentity nonzero elements are the two Frobenius orbits interchanged by inversion (2 has order three modulo seven and −1 is outside its subgroup). The sum of their traces is 1, as the trace of the sum of all nonzero elements is zero and Tr(1)=1. Thus precisely the within-fiber edges of π are bad, giving 8·binom(8,2)=224.

## A203069: bounded displacement need not give eventual periodicity

[OEIS A203069](https://oeis.org/A203069) takes the least unused positive integer giving an odd composite sum with the preceding term. Its reported displacement-eight result gives a bounded frontier; at a cut, missing and prematurely used values balance separately in each parity and lie within distance eight of the cut. This is a comparison of finite-frontier ideas, not an implication between the sequence and the seam.

In fact the displacement sequence a(n)−n is **not eventually periodic**, independently of the reported bounds; [Hadamard independently proved this same obstruction](https://github.com/eliottcassidy2000/math/blob/49cde1824a29508f91b8e345c1096e5b70d128dc/research/a203069_aperiodic_offsets_and_additive_seam_displacement.md). Suppose it were, and replace its period by an even period H. For all large n, a(n+H)=a(n)+H. First no integer y can be missed forever: take any sufficiently late index of y's parity; if y stayed unused then along that entire phase it would be a smaller rejected candidate, so a(n−1)+y+kH would always be prime. A positive-step arithmetic progression cannot consist entirely of primes: a prime term divides a larger term obtained by advancing the progression by that prime number of steps. Thus under the periodicity assumption every value appears. Choose n so late that all finite early values are used. If any smaller unused candidate y of the correct parity is skipped at n, its unique occurrence is in the periodic tail and strictly later than n. Translating its occurrence by kH shows y+kH stays unused at n+kH, and it is still smaller than the chosen term. This again forces an impossible all-prime progression. Consequently after startup the sequence always chooses the least unused integer of the correct parity. Each parity is then listed in increasing order, and once the finitely many prefix values have been passed, a(n)=n because the parity counts are fixed. This is impossible at infinitely many n with 2n−1 prime. So bounded displacement and a finite frontier do not give an autonomous periodic model: the arithmetic input still matters.

Here the finite-seam repair uses something stronger than a bounded frontier: exact parity on four comparisons and the location of the allowed fibers. It yields a deterministic conclusion even when the row covectors are arbitrary.

## Exact replay (finite counts and upper construction)

The replay checks the Turán deficit arithmetic, quadratic signs, 172,032 local sign identities, and all 2,016 comparisons for the F₈ upper construction. The proofs of the clique lemma and the use of Brouwer are analytical.

```js
const assert=b=>{if(!b)throw Error('failed')};
const C2=n=>n*(n-1)/2, defect=(n,r)=>Array.from({length:r},(_,i)=>C2(Math.floor(n/r)+(i<n%r))).reduce((a,b)=>a+b,0);
const rows=[];for(let m=4;m<=9;m++)rows.push([m,m*(33-m),defect(32-m,6),m*(33-m)+2*defect(32-m,6)]);
assert(JSON.stringify(rows.map(r=>r[3]))==='[220,236,250,262,272,282]');
assert(C2(2)+defect(26,5)===56);
function bin(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a}
const gauss=n=>Array.from({length:n+1},(_,k)=>bin(n,k)*(-1)**(k*(k+1)/2)).reduce((a,b)=>a+b,0);
assert(gauss(10)===-32&&gauss(12)===-64);
const dot=(x,y)=>{let z=x&y,p=0;while(z){p^=1;z&=z-1}return p};
let parity=0;
for(let d=1;d<8;d++)for(let u=1;u<8;u++)if(d!==u)for(let f=0;f<4096;f++){
 const A=f&7,B=f>>3&7,C=f>>6&7,D=f>>9&7;
 assert((dot(A^C,u)^dot(A^D,u^d)^dot(B^C,u^d)^dot(B^D,u))===(dot(A^B,d)^dot(C^D,d)));parity++;
}
const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&8)x^=11}return z};
const inv=x=>x?Array.from({length:8},(_,y)=>y).find(y=>mul(x,y)===1):0;
const tr=x=>{const y=mul(x,x);return x^y^mul(y,y)};
let upper=0;
for(let x=0;x<64;x++)for(let y=x+1;y<64;y++){const a=x&7,b=y&7;const q=tr(mul(inv(a)^inv(b),a^b));assert(q===Number(a!==b));upper+=1-q;}
assert(upper===224);console.log({rows,parity,upper});
```
