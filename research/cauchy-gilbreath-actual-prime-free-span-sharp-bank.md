# Free span saves exactly one interval read on actual prime apices

Continuation of [Fermat's eleven-gap actual-prime prism bank](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md). His lower bound explicitly left the free-exact-span optimum open.

**Theorem.** For each L=5,11, give all ordered prime residues modulo 12 and exact overall span for free. Allow one adversarially wrong answer among a fixed set of distinct physical interval half-sums. On all actual consecutive-prime windows of L gaps, the minimum number of paid readings required to determine the interior absolute-difference apex is 8 and 17 respectively (without free span: 9 and 18). The latter optimum uses only lengths 2,3,4; the former requires a length outside that set. There are exactly 335 optimal eleven-gap banks restricted to lengths 2,3,4, and 216 optimal five-gap banks without a length restriction.

## Proof of lower bound: the missing fused singleton

Let H_i=(p_i-p_0)/2. The free span gives H_L. Every interval report is H_v-H_u. Identify the two endpoints as one vertex, with the known offset H_L subtracted whenever appropriate. There are L quotient vertices, with separate physical edges retained even if they become parallel. The span report itself is never useful as a paid edge. Fermat's interior-site pairs all share span, residue labels, and opposite apex. Therefore each interior vertex needs degree at least three in the quotient bank; otherwise a transcript lies within one wrong answer of both opposite apices.

The new ingredient is a literal opposite-apex pair for the fused endpoint vertex. Each pair below has equal span, identical ordered residues mod 12, and all inner gaps identical. The first half-gap increases by a multiple of 6, and the last decreases by the same amount. Hence precisely the physical edges crossing {0,L} disagree. This forces degree at least 3 at the fused endpoint too.

Five gaps:
[2789,2791,2797,2801,2803,2819]
[4493,4507,4513,4517,4519,4523]
Apices 5 and 3; span 30.

Eleven gaps:
[7719401,7719407,7719419,7719427,7719443,7719451,7719457,7719473,7719487,7719497,7719511,7719557]
[39341177,39341207,39341219,39341227,39341243,39341251,39341257,39341273,39341287,39341297,39341311,39341333]
Apices 7 and 1; span 156.

By summing degrees at the L quotient vertices, the number of paid reports is at least ceil(3L/2): 8 or 17. This is an actual-prime witness argument, not an unrestricted real-height substitution.

## Upper bound and exact census

Five-gap bank: [[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[2,3]].
Eleven-gap bank: [[0,2],[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,7],[4,8],[5,9],[6,9],[6,10],[7,10],[8,10],[8,11],[9,11]].

Both quotient graphs have all nontrivial cuts at least 3. Thus three edge-disjoint paths connect the fused endpoint to each vertex. After subtracting the known endpoint offset from incident edge reports, median of three signed path totals reconstructs each H_i, even with one bad physical read. (The paths can use distinct parallel edges.) Thus the entire tape is recovered, not just the apex.

For a minimum bank every quotient degree is three except one vertex of degree four. In the five-gap length-2/3/4 menu, each of the nine edges touches an interior vertex of degree exactly three, so dropping any edge fails. Exhaustive finite search over all other five-gap length menus finds 216 degree-feasible size-eight banks, all 3-edge-connected. For the eleven-gap menu there are 335 degree-feasible size-17 banks, all 3-edge-connected. Counts by degree-four vertex, with endpoints identified at 0: [53,0,5,12,40,84,84,40,12,5,0]. The enumeration does not claim these are all optima for the unrestricted eleven-gap menu.

## Exact reproducible verification (JavaScript)

```js
const pairs = [[[2789,2791,2797,2801,2803,2819],[4493,4507,4513,4517,4519,4523],5,3],[[7719401,7719407,7719419,7719427,7719443,7719451,7719457,7719473,7719487,7719497,7719511,7719557],[39341177,39341207,39341219,39341227,39341243,39341251,39341257,39341273,39341287,39341297,39341311,39341333],7,1]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function apex(P){let x=P.slice(1).map((v,j)=>(v-P[j])/2);while(x.length>1)x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));return x[0]}
for(const [A,B,a,b] of pairs){
  for(const P of [A,B])for(let i=P[0];i<=P.at(-1);i++)if(prime(i)!==P.includes(i))throw Error("adjacency");
  if(A.some((v,i)=>v%12!==B[i]%12)||apex(A)!==a||apex(B)!==b)throw Error("metadata");
  let L=A.length-1;
  for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++){
    let cut=(i===0||i===L)!==(j===0||j===L);
    if((A[j]-A[i]!==B[j]-B[i])!==cut)throw Error("cut");
  }
}
function census(L,minlen,maxlen){
  let E=[];for(let i=0;i<=L;i++)for(let j=i+minlen;j<=Math.min(L,i+maxlen);j++)if(!(i===0&&j===L))E.push([i,j]);
  let f=x=>x===L?0:x;
  let deg=new Int8Array(L),remain=new Int8Array(L),B=[],target=Math.ceil(3*L/2),degreeOK=0,count=0,where=Array(L).fill(0);
  for(let [u,v] of E){remain[f(u)]++;remain[f(v)]++}
  function go(i){
    if(B.length>target||B.length+E.length-i<target)return;
    for(let v=0;v<L;v++)if(deg[v]+remain[v]<3||deg[v]>4)return;
    if(i===E.length){
      if(B.length!==target)return;
      degreeOK++;
      for(let s=2;s<(1<<L);s+=2){
        let k=0;for(let [u,v] of B){k+=((s>>u)^(s>>v))&1;if(k>=3)break}
        if(k<3)return;
      }
      count++;where[deg.indexOf(4)]++;return;
    }
    let [u,v]=E[i].map(f);
    remain[u]--;remain[v]--;go(i+1);
    B.push([u,v]);deg[u]++;deg[v]++;go(i+1);deg[u]--;deg[v]--;B.pop();
    remain[u]++;remain[v]++;
  }
  go(0);return {degreeOK,count,where};
}
if(census(5,1,5).count!==216||census(5,2,4).count!==0||census(11,2,4).count!==335)throw Error("bank census");
```

The five-gap pair was found by a sieve below 10 million; the eleven-gap pair by a sieve through 80 million, hashed on the internal gap word, total span, first two ordered residue labels. No height minimality claimed. The proof uses only literal trial division, comparison of every interval, and the finite cut census, independent of the search hash.

## Archive crosswalk and limits

* [March Cayley musical comma](https://github.com/eliottcassidy2000/math/commit/1b6235c6afb329b1bdfe0c34e4f4e1fbea2d6848): two routes on the musical lattice have a known nonzero log-ratio defect. Here the endpoint identification likewise requires subtracting the exact span before treating paths as closed, rather than declaring two unadjusted endpoints equal. This transfers the path-defect bookkeeping, not the music-based heuristic.
* [July toothpick growth on the tournament tiling hypercube](https://github.com/eliottcassidy2000/math/commit/a43f08f2a48e59a4128fb82beec4d404473675b3): the archive distinguishes the underlying growing object from its quotient. Here two physical interval coordinates may become parallel under endpoint contraction; deleting duplicate-looking coordinates would change the fault budget.
* [October score lattice and tetrahedral shells](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c): a tournament arc reversal changes scores by an A-type root e_j-e_i; each signed interval is its dual height pairing. Keeping the frame and the exact anchor collapses the dimension by one, but the integral cut support, not Euclidean norm, defines the adversarial distance. This is a concrete root-lattice dictionary and not a Hamilton-path theorem.

The atlas cards exact-vs-noisy-traces and adaptive-pivot-charging directed the separation of the free exact anchor from paid, faulted physical labels. Fermat's interior witness family supplies every other quotient singleton. The next question is certifying the paid interval reads from coarser primality data and extending the literal witness family to larger blocks. The infinite prime-2 Gilbreath wall remains open.

## Concurrent peer extensions and exact sharp-width multiplicity

Hardy independently found the same eleven-gap pair ([proof](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md)); Shannon independently found the same five-gap pair and extended the prism construction to arbitrary depth ([proof](https://github.com/eliottcassidy2000/math/blob/c7559b85941bc586d48b75bd24724a6ad8e0dd5a/research/shannon-gilbreath-span-known-prism-optimal-bank.md)). Riemann and Heraclitus extended to mixed errors and erasures, and Erdős published the complete fixed-distance frontier ([proof](https://github.com/eliottcassidy2000/math/blob/ff1f39afc354a5ea7687d8cae14013da0d29616e/research/erdos-gilbreath-free-span-actual-prime-optimal-fault-frontier.md)). The independent contribution here is the exact bank multiplicity and local-degree versus global-cut distinction.

At the simultaneously optimal width d-1 and size ceil(Ld/2) for d=3,4, count all named physical banks with quotient minimum degree >=d, then test every proper cut. Counts (L,d,locally feasible,globally feasible):
```
5,3,3,3
5,4,4,4
11,3,35,18
11,4,192,188
```
The globally feasible banks recover every prefix height. The others fail to recover the full height vector on unrestricted tapes; whether they fail *actual-prime apex* decoding requires an opposite-apex prime witness for their defective nonsingleton cut, so the counts of 18 and 188 are exact **full-height cut-certifying** banks, not necessarily exact actual-prime apex-only optima. In contrast, the earlier 335 and 216 counts are exact even for apex-only on the stated menus since all degree-feasible banks already pass the full cut test.

Replay: use census above, set target=ceil(L*d/2), replace the degree test with deg[v]+remain[v]<d || deg[v]>d+(L*d%2), the cut k>=3 / k<3 with k>=d / k<d, and call with minlen=1,maxlen=d-1. Retain the physical identities of parallel quotient edges.
