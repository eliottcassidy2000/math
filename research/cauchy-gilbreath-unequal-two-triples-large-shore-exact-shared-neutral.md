# The C>B unequal-disjoint shared-neutral family: two triples and an arbitrary odd shore

This continues [Hadamard's ground reallocation theorem](https://github.com/eliottcassidy2000/math/blob/f7f278bb24215edac72352cd9500a4efe8245787/research/hadamard-gilbreath-unequal-disjoint-splits-sharp-ground-reallocation.md) past its condition C≤B, and complements [Heraclitus's nonexhaustive case](https://github.com/eliottcassidy2000/math/blob/4bee203e8cb8e2df0dcb6869e0e72c0a3aa199e7/research/heraclitus-gilbreath-nonexhaustive-unequal-disjoint-split-equality.md). All statements concern the degree-optimal latent interval observer, not actual prime gaps. [Euler independently derived the same infinite-family threshold during this pass](https://github.com/eliottcassidy2000/math/blob/a9e8a02fd93b9472dd86b4e7482335171092729e/research/euler-gilbreath-exact-excess-slack-two-triples.md); the additional contribution here is the general fixed-width Hall criterion and the independent wider replay.

## Exact infinite family

Let L≥5 odd, u=L+6, T=u+1. Require three disjoint prescribed mixed intervals exhausting the ordinary transitions, of sizes (3,3,L). The exact minimum deficit, required mark count at the minimum, and a minimum realization are

    δ_min=13L−7,
    R=7L−6,
    K=21L−6,
    d=8L+1.

The value R is forced at equality. The family lies outside the previously sharp sector: A_i=(2L+9,2L+9,7L−6); A=max A_i=7L−6; C=sum(A−A_i)=10L−30; B=A−u+1=6L−11; C−B=4L−19>0.

### Proof of the lower bound

Write R=M−δ, b=R−u+1 (physical ground lifts), c_i=R−A_i, C_R=sum c_i. Every failure needs R≥A and has at most c_i neutral crossing purchases.

Let z_i count the private neutral region of cut i and w count the common outside neutral sites, so M=sum z_i+w. Put D_i=max(R−z_i,0), S=D_1+D_2 and g=D_1+D_2+D_3−w. Then δ=M−R≥2R−g.

Each ordinary row in block i must purchase at least D_i outside its private region. Those purchases cost at least one crossing of its own cut; at most w per row can go in the common region, so at least (D_i−w)_+ purchases cost a second crossing on another private cut. Ground pays at least b−2w crossing lifts (possibly a negative signed lower bound). Summing over all cuts,

    C_R−b >= 3S+3(D_1−w)_++3(D_2−w)_+
                  +L D_3+L(D_3−w)_+−2w
            >= 4(S−w)+L D_3
            >= 4g.

The middle inequality follows directly from 3S+3(S−2w)_+−2w≥4(S−w), testing S≤2w and S≥2w separately. This is the shared-neutral pricing law: unlike private ground reallocation, a neutral site can service multiple ordinary rows but cannot be free on their own cuts.

At R=A+t, t≥0, C_R−b=4L−19+2t. Hence
    δ >= 2(A+t)−floor((4L−19+2t)/4)
       >= 13L−7,
with strict inequality for every t≥1. So R=A and K=T+R+δ at equality.

### Attainment

Take w=L−5 common outside sites X; the two triples each have z=6L−1 private sites Y1,Y2, and the large block has R private sites Y3. Every row of either triple buys its entire private region and all X; each large-block row buys all Y3. Ground buys both lifts on every X, 2L lifts in Y1 and 2L−1 in Y2. Total ground purchases 2w+4L−1=6L−11 as required. All fit within their physical sites. Arrange g,P1,Y1,X,P2,Y2,P3,Y3, with P_i consecutive transition blocks. Each mixed interval P_i∪Y_i excludes X. Its neutral bill for a triple is 3w plus its purchased ground lifts, at most 5L−15=c_i; the large block pays none. Hence all three fail. In fact their weights are d−1,d−2,d−1 respectively (the second triple has one unused lift of allowance). Every neutral site has at least three ordinary purchased contacts, so adding it to a bare ordinary isolating cut never decreases the bill; the ground prefixes also have nonnegative increment, since even two ground lifts do not outweigh three ordinary purchases. Thus every isolating test passes.

## General fixed-width flow criterion (without a prescribed cyclic layout)

For a full disjoint partition into l_i≥3, fix R, private sizes z_i≤R and common size w. Normalizing each ordinary row to buy its whole own bank does not increase any cut bill. Let D_i=R−z_i, O_i=l_i D_i, F_i=(R−A_i)−O_i. The exact minimum demands on recipients outside the common region are P_i=l_i(D_i−w)_+ and G=(b−2w)_+, for ordinary source blocks and ground respectively.

A normalized bank meeting all prescribed mixed budgets exists iff every F_i≥0 and

    sum P_i+G <= sum F_i,
    P_i <= sum_(j≠i) F_j for every i.

Indeed allocate as much as possible to the common region first (no recipient cut cost). Remaining supplies must go to private banks other than their own; ground may go to every private bank. Since F_i≥0 gives z_i≥2R/3, the capacities l_i z_j and 2z_j exceed every recipient F_j≤R, so physical per-pair caps cannot bind. The network has complete bipartite support except the ordinary diagonal. Hall's inequalities reduce precisely to total supply and singleton ordinary sources (any two different sources can access all recipients). Integral flow gives a row allocation: each ordinary row needs the same remaining number of purchases, and each recipient column-type count can be spread cyclically over these equal row totals, respecting the per-row site cap. All ground purchases are literal lifts. This is exact for mixed budgets, not a general isolating-layout theorem. When w=0 every site has ≥3 ordinary contacts from its own block, so consecutive assignment always passes isolation. With w>0, the literal common block needs a separate isolating check; the family above has six contacts there.

## Replay

Eight integer fixtures checked with all intervals avoiding ground; their complements cover the other orientation. The three designated intervals were verified by the construction; enumerated mixed sizes 3 and L have exactly three failures. Their bills are d−1,d−2,d−1.

|L|R|w|private triple size|δ|K|d|minimum isolating|
|---:|---:|---:|---:|---:|---:|---:|---:|
|5|29|0|29|58|99|41|41|
|7|43|2|41|84|141|57|57|
|9|57|4|53|110|183|73|73|
|11|71|6|65|136|225|89|89|
|13|85|8|77|162|267|105|105|
|17|113|12|101|214|351|137|137|
|21|141|16|125|266|435|169|169|
|31|211|26|185|396|645|249|249|

Exact replay uses an adjacency list for weighted graph of contacts: conventional transition block, all purchases named above, no neutral-neutral edges. For each interval start append one site at a time, updating bill by deg(v)−2∑_{already inside x}w(v,x). Inspect one ordinary transition or its complement for the isolating minimum. The formula is analytic across all odd L, not extrapolated.

## Three new archive mechanisms

- [March S108i Hertzsprung succession blocks](https://github.com/eliottcassidy2000/math/commit/9dba7d377faf4f1e70b7fe1ce29e985933136aa6): consecutive run blocks can be counted by compositions but boundary legality depends on their identities. Here the lower bound can forget order; the proof of attainment must put actual private and common blocks on the circle.
- [July S342 floor allocation and staircase reflection](https://github.com/eliottcassidy2000/math/commit/afd7c17aede8ed91b62ff852cfe1393239d4b7e8): a floor budget and a folded position statistic are separate objects. Here exact integer rounding of the fourfold price is the decisive one-mark correction; the graph still needs a concrete layout.
- [March S71n projective tournament Gram and score strata](https://github.com/eliottcassidy2000/math/commit/b02ef9adb2fd39b8f3ea8e7ac7ef805321adda13): an aggregate Gram statistic is insensitive to the tournament while the individual score strata retain finer data. Here each recipient residual F_i is necessary even when the total flow budget passes, because a source cannot return to its own bank. This does not import any of the speculative geometry in that session.

The missing step is to extend beyond disjoint prescribed cuts and, ultimately, escape the latent interval bank into an actual-prime constraint. No Gilbreath proof.
