# Two opposite arcs make a four-type tournament gate

## Exact classification

Fix four vertices and choose two switchable arcs. The four assignments hit the four tournament isomorphism types iff the arcs are vertex-disjoint and the four frozen cross-arcs form an odd parity pattern in the 2×2 orientation matrix from one pair to the other. Thus 24 of the 240 two-dimensional faces of the six-bit cube are complete (3 possible disjoint control pairs, 8 frozen patterns each).

Necessity of disjointness is immediate from the score lists. The source plus directed triangle has scores (1,1,1,3), all odd, while the sink plus triangle has scores (0,2,2,2), all even. A vertex outside the two switches could not see its score change parity. When the switches are disjoint, any all-odd or all-even assignment requires opposite frozen outdegree parities at the two endpoints of each pair. In the frozen cross matrix this is equivalent to odd total parity: on each shore the XOR of the two endpoint parities is the same parity of the four bits. Conversely the eight odd matrices have Hamming weight one or three and are all equivalent by swapping within the two pairs and possibly taking converse. A transitive starting order 0<1<2<3 with switchable 02 and 13 is a witness. Switching neither, only 02, only 13, or both gives respectively transitive, sink plus triangle, source plus triangle, and strong. Their directed Hamilton-path counts are 1,3,3,5, respectively (see replay). The all-odd and all-even states are opposite corners. The other two corners have mixed score parity.

The four classes are unmarked and distinct. The Hamilton count alone, by contrast, cannot tell the two single-switch corners apart. The four-class criterion is different from the [fixed-square XOR frame](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md), which intentionally keeps the same isomorphism type under all four assignments.

## A four-child toothpick family with a provably lossy observer

In the [archived tournament toothpick diagram](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/05-knowledge/results/toothpick_grammar_creators_20261116/TOOTHPICK.md), a contact is an actual deletion-class edge and growth is nonuniform. Use a fixed four-vertex block per growth step for a different exact family. For a word of m local choices, take the serial sum of its m four-vertex gates, all arcs from earlier blocks to later blocks. Strong components of any tournament are canonically linearly ordered; each is within one block. Group the canonical SCC list into runs of exactly four vertices (sum component sizes, allowing no split). This recovers all original block classes, so the 4^m words at depth m give pairwise nonisomorphic tournaments. Appending a block gives a four-child tree in the four-vertex extension graph, with a two-flip square on each sibling set. No claim is made that the one-vertex extension graph is a tree.

Hamilton paths necessarily visit the blocks in order. Their count is 3^a 5^b where a is the number of single-switch blocks and b the number of double-switch blocks. This scalar takes exactly (m+1)(m+2)/2 values; its exact multiplicity at (a,b) is multinomial(m; a,b,m−a−b)·2^a. In particular, simply knowing H, even exactly or in every residue, cannot recover which port choices gave it; this is a structured collision bank for Chan–Pak-style Hamilton count readouts, not an improvement of the universal relabeling bound. The [±100 mirror](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md) is a separate concrete comparison: its common difference cone similarly erases the very mark that distinguishes its arithmetic realizations. Here the two source/sink types give an unconditional tournament example of an erased mark.

## Exact duration-only repair of the partner bias

Use [the nine-clock conditional return law](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md). For ell mixed visits, the only nonconstant surviving eigenvalue is rho_ell = (1/2)(−1/2)^(ell−1), and Pr(ell)=(1/3)(2/3)^(ell−1), conditional on entering mixed. Suppose admission may depend on duration and private randomization but not on the returned labels. Exact uniformity of admitted returns is equivalent to the admitted signed mass sum being zero. The signed mass without filtering is 1/8, yielding the known TV gap 1/12. Each rejected excursion of mass w can remove at most w/2 signed mass. Thus every exact uniformizer rejects at least 1/4, and equality is achieved by admitting one quarter of ell=1 returns and every longer return. The optimum is **3/4 acceptance**. This procedure needs no shore or partner readout.

No nonempty deterministic set of admitted lengths gives an exactly uniform one-excursion return. The signed masses are (1/6)(−1/3)^(ell−1). If ell₀ is the first admitted length, the sum of absolute masses at all later lengths is half the first term, so they cannot cancel it. This argument is for decisions taking duration alone, not trajectory labels or multi-excursion stopping rules. Repeating the optimal randomized filter from each new clean state produces an exact uniform accepted state, since the admitted relative return is uniform from every start. In the model where each trial starts by forcing entry into mixed and counting that entry as one step, the mean trial duration is 4 steps, hence the mean total of independent regenerating trials is 16/3 steps. This expected time does not count rejected attempts to enter mixed from a raw, unconditioned switch chain.

## Arithmetic comparisons: keep the cancellation mechanisms separate

The 1/12 is a convergent signed geometric calculation and a nonnegative TV distance. The value ζ(−1)=−1/12, from [DLMF §25.6](https://dlmf.nist.gov/25.6), is an analytic-continuation identity, not the same normalization.

In the [archived CM comparison](https://github.com/eliottcassidy2000/math/blob/c42f14f379eef85a28a30b89f17155387429c78d/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md), class-number-one discriminants −19 and −163 have j-values −96³ and −640320³. They give a genuine *first-correction* analogue, not the source of the partner law. Put E=exp(π√D) and A=M³+744. The [j-series](https://dlmf.nist.gov/23.17#E5) at the signed Fourier parameter −1/E gives E=A−196884/E+O(E^(−2)). The correction E₁=A−196884/A cancels the first residual term; log(E₁)/√D therefore has error O(A^(−3)/√D), instead of order A^(−2)/√D from log(A)/√D. The common move is to preserve a signed correction and cancel it at its actual scale. The CM approximation, the zeta value, and the finite matching spectrum are separate mechanisms.

## Finite replay

```js
const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);function kind(x){let d=[0,0,0,0];E.forEach(([i,j],k)=>d[(x>>k&1)?j:i]++);return d.sort().join('');}let runs={},out=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let good=[];for(let x=0;x<64;x++){if(x>>i&1||x>>j&1)continue;let cs=[x,x^1<<i,x^1<<j,x^1<<i^1<<j].map(kind);if(new Set(cs).size===4)good.push([x,cs]);}out.push([E[i].join(''),E[j].join(''),good]);}
if(out.filter(x=>x[2].length).length!==3 || out.some(x=>x[2].length && x[2].length!==8))throw Error("square");
function perm(a){return a.length ? a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(b=>[x,...b])):[[]];}
const hc=[0,2,16,18].map(x=>perm([0,1,2,3]).filter(t=>t.slice(1).every((b,i)=>{
  let a=t[i],j=E.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));
  return +(b<a)===(x>>j&1);
})).length);
if(hc.join()!=="1,3,3,5")throw Error("paths");
```
