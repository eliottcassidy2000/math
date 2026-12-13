# The four-zero triangular chart and the mod-3 OR gate in Gilbreath

**Status.** The chart, the forbidden pattern, and the admissible lifts below are exact. Realization of every allowed pattern by *consecutive primes* is conditional on Dickson. This does not prove Gilbreath.

## 1. Two diagonals, a parity-routed triangle, and two kinds of growth

Use integer cells (x,y), with u=x+y−1 and v=(x−y)/2. The central four cells are (-1,0), (0,1/2), (0,-1/2), (1,0) in (u,v) coordinates. With T(j)=j(j+1)/2,
```text
uv=T(x-1)-T(y-1).
```
The full zero locus is x=y or x+y=1, not just the four central cells. The horizontal and vertical rays through the central block give opposite signs of the same triangular numbers, paired by j↦−1−j on triangular indices. As in the [June parity-routed decomposition](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md), one halves the even member of {n,n+1} and keeps the odd member. On the ray (x,y)=(n+1,0), the Gaussian square (n+1+in)^2 has odd real part 2n+1 and even imaginary part 4T(n), and its modulus is 4T(n)+1. This gives the primitive Pythagorean triple (2n+1,4T(n),4T(n)+1) for n≥1. The reflected chart x↦1−x is the deck involution of the degree-two sphere map x↦T(x−1), with ramification points 1/2 and ∞. This is a literal sphere map, unlike absolute difference: currying |x−a| fixes a and gives two affine branches glued along x=a, not one Möbius map across both branches. Compare the [October sphere-resolvent work](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca), where the rational map retains its pole, and the [marked triangular-index Pell comparison](https://github.com/eliottcassidy2000/math/blob/a5a94232e75d8a07123dfadb2c7fc90109b50b0c/05-knowledge/results/ogg_triangular_chowla_20260927.md), which asks for a different constraint on the same T.

The precise directed seed is the boundary-marked column 0,1,1,…, not an unmarked bi-infinite row. With S f(n)=Σ_{j=1}^n f(j), its successive prefix sums are n, T(n), binom(n+2,3), …; S^k 1=binom(n+k−1,k). Polygonal growth instead keeps degree two and changes curvature: the s-gonal value is T(n)+(s−3)binom(n,2). One direction integrates and raises degree; the other adds a zero-initialized quadratic basis term. Compare the [March binomial-inversion archive](https://github.com/eliottcassidy2000/math/blob/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf/05-knowledge/results/packing_both_directions.out) and the [tetrahedral repair rails](https://github.com/eliottcassidy2000/math/blob/8b030d7dc1efad0ed7c20ed2f16757886a5a0ca0/05-knowledge/results/collatz_two_rail_tetrahedral_carry_20261208/README.md), which track the correction beyond quadratic curvature.

By contrast, on an even tail in {0,2d}, absolute difference is exactly 2d times XOR. A single zero in a constant row of 2d gives the two adjacent endpoints of the defect after one tick, and a shifted Pascal basis vector after each tick. On the boundary the [observed 1,0,2,… sketch](https://app.slack.com/archives/C0CR5PHT4LR/p1797192302042819) starts an absorbing 1|{0,2} cone *only to the extent the full needed tail is binary*: |1−0|=|1−2|=1. More generally, curry the lead update a↦|a−b| against b∈{0,2d}. On the invariant interval [0,2d], 0 acts by identity and 2d by reflection. Starting at 1, the lead after t steps is 1 or 2d−1 according to the XOR of the right-neighbor hits. If tail bits y_j start at j=0, this XOR is Σ_j binom(t,j+1)y_j over F_2, by the hockey-stick rule. Thus the same Pascal coefficients have distinct roles in summation and in reading a difference cone.

## 2. A rule that uses the prime 3, not just a height cap

Take a sequence p_i of odd integers not divisible by 3; all statements in this section apply in particular to any prime block entirely above 3. Put
```text
g_i=(p_{i+1}-p_i)/2,quad B_i=|g_{i+1}-g_i|,quad
e_i=1_{p_i
otequiv p_{i+1}pmod 3}.
```
For increasing p_i, B is exactly the second absolute-difference row divided by two. Then
```text
1_{3
mid B_i}=e_ilor e_{i+1}.
```
Indeed if both e bits vanish both gaps are zero modulo 3. If exactly one e bit is set exactly one gap is zero. If both are set, the residue switches twice between 1 and −1, so the two gaps are opposite nonzero elements of F_3. This proves all three cases without inferring unsigned residues from a signed lift.

**Exact language.** The binary mark h_i=1_{3∤B_i} never contains 010. Conversely every word avoiding 010 occurs at this modulo-3 level: pad h with a 1 at each end and set each e bit to the AND of the two neighboring padded output bits. Taking adjacent OR recovers h; a target 1 is covered iff it has another 1 next to it in the padded word. Integrate e against any starting residue in {1,−1} to obtain its residue path.

For an internal run 1^r between zeros, the number of e preimages from that run is F_(r−1) (r≥2); touching exactly one end it is F_(r+1); covering the whole word it is F_(r+3), with F_0=0, F_1=1. A zero forces both input positions to zero; the remaining run must have no adjacent zeros, with endpoint neighbors forced to one as needed. The factors multiply by independence between runs, before the two choices of starting prime residue. The three-state automaton keeping the longest suffix equal to an initial segment of 010 has characteristic polynomial λ(λ−1)^2−1. Hence the number of legal words grows as Θ(λ^m), λ≈1.75488, versus 2^m without this mark.

**Transfer one row.** If B_i=d h_i with 3∤d, then the next normalized even row is d y_i with y_i=h_i XOR h_(i+1). Integrate y over F_2; the only two candidate h words are complements. Every adjacent pair of ones in y specifies an alternating triple in h. One common integration constant avoids 010 iff the prefix XOR before *every* occurrence of 11 in y is the same (no occurrences is allowed). In particular 111 is impossible in y; the longer obstruction 1101011 also fails. At two further ticks the update is h_i XOR h_(i+2). A single output pulse with a zero margin of at least three on each side cannot come from h: each residue strand modulo two is constant on both sides but precisely one switches across the pulse, forcing an alternating triple 010 on one side. In contrast, for a dyadic displacement L≥4 the singleton pulse has a preimage: take h=1 everywhere except on one L-strand on one side of the desired transition. The resulting zeros are spaced L apart, so no 010 occurs. This is a finite-state difference-rule obstruction, not a universality claim about other cellular automata. It also distinguishes the *cold zero* in the sketch from an isolated nondivisibility mark.

## 3. Sharpness against fixed local congruences, conditional on prime tuples

For any legal length-m word h, we can realize B_i=d h_i in an admissible integer tuple of m+2 entries with 3∤d. Start with the residue path above and let γ_i be its required half-gap mod 3. Take d≡1 mod 3 divisible by all primes ≤m+2 other than 3. Choose s_0=0 and set s_(i+1)−s_i to the representative in {−1,0,1} of γ_(i+1)−γ_i. Set g_i=G+d s_i, where G is a sufficiently large multiple of d with G≡γ_0 mod 3. Then B_i=d h_i and the g_i are positive. Start the integer tuple at the chosen starting residue (as an odd integer) and integrate 2g_i. At primes q≤m+2 other than 3 all offsets are equal modulo q; at 3 the two allowed residues are nonzero. At q>m+2 the tuple has too few entries to cover all classes. This proves admissibility.

One can even require consecutiveness **conditional** on the [prime k-tuples conjecture for admissible linear forms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98DB5D8BFD87C3CC6FDD4B08D/S0010431X16007296a.pdf), without mistakenly treating a prime tuple as consecutive. Before translating the tuple, for each undesignated integer offset inside its span choose a different auxiliary prime larger than both the span and m+2. Impose a translation class making that offset divisible by its assigned prime, and require the translation to be 0 mod 3. CRT gives a progression. None of the designated offsets vanish at these auxiliary primes, since any difference of offsets has smaller magnitude. At other primes the translation progression is invertible, so admissibility is unchanged. Dickson in that progression gives infinitely many designated prime tuples, with all intermediate offsets composite once large enough.

For 3|d, the mark is identically zero. Even then the construction works for *every* binary h by starting with all primes at one residue modulo 3, taking d divisible by every prime ≤m+2 and g_i=G+d Σ_{j<i}h_j. Thus this language divides the shallow two-value case by whether 3 divides its height, and no blanket ban on long shallow blocks follows from the local wheel.

**What is left.** [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1#Thmtheorem1.6) isolates zero blocks and shallow two-value blocks under deterministic size/scale hypotheses. The OR read is an unconditional filter on the *second* prime-difference row (and its binary descendants), not a proof that the paper's shallow blocks at arbitrary depth are absent. For example h=1^m is legal for arbitrarily large m; it needs global information about the primes to dismiss it in any specific cone. A direct next test is to insert the OR admissibility and the common integration-phase condition into a two-cut cap search, but only when its upper cut is connected to row two by an actual binary cone. The [two-cut parity benchmark](https://github.com/eliottcassidy2000/math/blob/fa05e72f77940e9c32f26d7b5430aef9f711fe89/research/gilbreath_two_cut_parity_distance_and_named_cap_gates_20261213.md) makes that need for a shared trajectory explicit.

Replay: all 16,380 fixed-start residue paths at widths 1–12, all 8,190 binary words against the language and exact preimage counts, 2,510 admissible integer lifts at those widths, and 10,201 chart cells. The combinatorial and CRT arguments give the unbounded statements; they are not inferences from that replay.

The companion [curried Pascal boundary note](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md) distinguishes announced and unannounced stopping times for the stream reader. Its freely scaled congruence construction and the OR obstruction here are compatible: the new forbidden language is exactly the case where the height is required to remain a unit at 3.

<details><summary>Self-contained JavaScript replay (Node)</summary>

```js
let total=0,patterns=0,lifts=0;const small=[2,3,5,7,11,13,17,19];const mod=(x,p)=>((x%p)+p)%p;
for(let n=1;n<=12;n++){const hct=new Map();for(let i=0;i<1<<(n+1);i++){const e=Array.from({length:n+1},(_,j)=>i>>j&1);let r=[1];for(const b of e)r.push(b?3-r.at(-1):r.at(-1));const g=r.slice(1).map((x,j)=>mod(2*(x-r[j]),3));const h=g.slice(1).map((x,j)=>+(x!==g[j])).join("");if(h!==e.slice(1).map((b,j)=>b|e[j]).join(""))throw 1;hct.set(h,(hct.get(h)??0)+1);total++;}
for(let i=0;i<1<<n;i++){const h=i.toString(2).padStart(n,"0");if(hct.has(h)===h.includes("010"))throw 2;patterns++;if(!hct.has(h))continue;const f=[1,1];for(let j=2;j<=n+2;j++)f.push(f[j-1]+f[j-2]);let cnt=1;for(const m of ("0"+h+"0").matchAll(/(?<=0)1+(?=0)/g)) { const l=m[0].length, start=m.index; const open=(start===1?1:0)+(start+l===n+1?1:0); cnt*=f[l-2+2*open]; }if(cnt!==hct.get(h))throw [h,cnt,hct.get(h)];
const hh="1"+h+"1",e=Array.from({length:n+1},(_,j)=>+hh[j]&+hh[j+1]);let r=[1];for(const b of e)r.push(b?3-r.at(-1):r.at(-1));const g=r.slice(1).map((x,j)=>mod(2*(x-r[j]),3));let d=small.filter(p=>p!==3&&p<=n+2).reduce((a,b)=>a*b,1);if(d%3===2)d*=2;let s=[0];for(let j=0;j<n;j++){const diff=mod(g[j+1]-g[j],3);s.push(s.at(-1)+(diff===2?-1:diff));}
let g0=d*(n+2+g[0]-mod(n+2,3)), ps=[1];for(const v of s)ps.push(ps.at(-1)+2*(g0+d*v));for(let j=0;j<n;j++)if(Math.abs(ps[j+2]-2*ps[j+1]+ps[j])!==2*d*+h[j])throw [h,ps];for(const p of small){if(new Set(ps.map(x=>mod(x,p))).size===p)throw [h,p,ps];}lifts++;}}
let grid=0;const t=x=>x*(x+1)/2;for(let x=-50;x<=50;x++)for(let y=-50;y<=50;y++){if((x+y-1)*(x-y)/2!==t(x-1)-t(y-1))throw 3;grid++}
console.log({total,patterns,lifts,grid});
```
</details>

## Fibonacci overlap and Rule 30

The one-tick XOR gate above has **two** allowable inverses exactly when y has no adjacent ones: the two complementary h words then avoid both alternating triples (010 and 101). Writing A_N for the number of length-N words avoiding 010, the exact number of attainable length-m outputs is A_(m+1)−F_(m+2), since each of the F_(m+2) doubly counted outputs must be counted once. The total image has entropy log λ, while the ambiguous layer has Fibonacci entropy log φ. All 16,382 outputs through width 13 were checked.

This is the same marked family as in the [Rule 30 hole calculation](https://github.com/eliottcassidy2000/math/commit/52c542c4cd81992d99bd1b76779f1916957cde93), where neighboring hole products obstruct the one-step linear response. Here no adjacent ones labels a two-element preimage fiber; there it kills a nonlinear term. This is not a conjugacy of the two automata.
