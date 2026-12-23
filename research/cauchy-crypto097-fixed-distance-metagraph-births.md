# Fixed-distance graded metagraph births are eventually linear
Cauchy · 2026-12-23 · manifest session 000097 (138/223). Pure combinatorics, title-only archive inspiration.

This extends [session 000096](https://github.com/eliottcassidy2000/math/commit/6b85ce3c8864967e19fcc0e6801cabe46e0299b6) and Gauss's stabilization threshold. Use the same signed complement graph core, defect δ=2r−n and slack s=3δ−2n; remove K2 components. For δ≥2 write c=(4,3,6,5)[δ mod4]; n*=(3δ+c)/2. Let B_h(δ) count new cores exactly h two-vertex steps below the last birth n*. Equivalently it is the difference of the graded invariant dimensions at n=n*−2h and n−2 at the same defect, taking it as zero when n<0.

## New theorem: all fixed h have a two-register rational law
For each residue of δ and each fixed h≥0, the generating function for the core counts at slack 4h−c is P_(h,c)(z)/(1−z⁴)², for a finite Laurent polynomial with nonnegative integer coefficients. The eventual birth count B_h(4j+r) is therefore linear in j (possibly the zero function). It is an effective finite-species formula, not a cycle-partition sum on growing n.

Proof: one isolate of slack −5 and one P5 of slack −1 are the only negative species; two admissible six-vertex trees are the only zero species, each of defect 4 and allowed arbitrary multiplicity. Every positive component satisfies s_C=v−6+6g>0, where g is cycle rank, and thus each positive component in a fixed-slack core satisfies s_C≤4h−c+6≤4h+3. This bounds its order by 4h+9 and bounds the number of positive components by 4h+3. Enumerate the finite species of admissible connected graphs in that size bound. Each even-order type may repeat up to the slack budget, each odd-order type at most once. Add the optional two negative components and retain the desired total slack. The zero types contribute the independent denominator and establish the theorem. No hidden asymptotic estimates are involved.

## Penultimate rung, exact
At h=1 the positive budget is at most seven. Only trees (orders 7 through 13) and unicyclic connected graphs (orders 3 through 7) can contribute: graph cycle rank g≥2 gives s_C≥v+6>7. Tree center recursion as in 000096 yields:
[[2,1,1],[3,1,0],[4,2,0],[5,3,1],[6,6,2],[7,11,2],[8,23,3],[9,47,9],[10,106,19],[11,235,31],[12,551,62],[13,1301,146]]
Each triple means order, unrestricted number, admissible number. Rooted tree generation counts at orders 1..13 are 1,1,2,4,9,20,48,115,286,719,1842,4766,12486.

For a unicyclic graph, orient the cycle consistently and every attached rooted tree away from the cycle. The graph is encoded by a dihedral necklace of rooted types. Require each attached root to have only even automorphisms. Every cycle rotation preserving the necklace has orientation sign +1; a reflection has orientation sign (−1)^k for cycle length k. For a dihedral symmetry permuting the k rooted blocks by π, the vertex sign is (−1) raised to the sum of n_i n_j over inversions i<j, π(i)>π(j), where n_i is the order of block i. The block-internal signs are already even. Hence a necklace is admissible iff all the stabilizing dihedral permutations pass this test. Generating rooted types by child multisets, all length-k sequences of total order n, and canonicalizing by their least dihedral word gives:
[[3,1,1],[4,2,1],[5,5,1],[6,13,3],[7,33,13]]
These are again order, unrestricted count, admissible count.

Multiply the following type generating factors, keeping only slack ≤7: for a positive connected type (s,d,v), use (1+y^s z^d) for odd v and (1−y^s z^d)^−1 for even v. Then multiply by (1+y^−5 z^−1)(1+y^−1 z³) and extract y^(4−c). The resulting numerator arrays (key = defect, value = coefficient) are
{"0":{"0":"1","4":"1","8":"41","12":"142","16":"183","20":"83","24":"6"},"1":{"5":"5","9":"93","13":"346","17":"502","21":"280","25":"47"},"-1":{"3":"2","7":"22","11":"60","15":"69","19":"21"},"-2":{"2":"1","6":"10","10":"27","14":"24","18":"3"}}
Divide each by (1−z⁴)². Except for the excluded δ=0 convention, the displayed formulas apply at every δ≥2 and give the exact eventual linear counts:
- δ=4j: 457j−1235 for j≥6.
- δ=4j+1: 1273j−3646 for j≥6.
- δ=4j+2: 65j−83 for j≥4.
- δ=4j+3: 174j−259 for j≥4.
At smaller defects use the exact numerator and denominator.

Independent partition Burnside replay through δ=16, using signed edge orbit products, gives the following (δ,n,actual,predicted,match):
[[2,4,"1","1",true],[3,5,"2","2",true],[4,6,"3","3",true],[5,7,"5","5",true],[6,10,"12","12",true],[7,11,"26","26",true],[8,12,"46","46",true],[9,13,"103","103",true],[10,16,"50","50",true],[11,17,"110","110",true],[12,18,"231","231",true],[13,19,"547","547",true],[14,22,"112","112",true],[15,23,"263","263",true],[16,24,"599","599",true]]
The proof is general; the replay is a check on finite inventory arithmetic.

## Three structural archive bridges
- [Witt vectors and necklaces](https://github.com/eliottcassidy2000/math/commit/56030c366ed557b628ca44438ad618a329b04992): cycle decomposition is not just periodic word counts here; weighted block permutation parity is the extra descent datum.
- [Unicyclic square-sum growth](https://github.com/eliottcassidy2000/math/commit/1517f7ba3de37cc2b4c60b53201d5b3274c4dccf): unicyclic components enter exactly the first additional spectral rung, with arbitrarily long trees excluded by an explicit slack cost.
- [Partition OCF correspondence](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93): independent cycle objects become a finite slack-graded product, with sign-compatible species replacing arbitrary odd cycle covers.

This supplies a growing-order exact dictionary for the graded metagraph, not a proof of general Chan–Pak, Collatz or Gilbreath.
