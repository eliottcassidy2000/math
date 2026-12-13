# Where the eight-state horned-sphere compression breaks in Chan–Pak

The [eight-state theorem](https://github.com/eliottcassidy2000/math/blob/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72/research/horned_exterior_minimal_tournament_state_orbit_20261213.md) measures the orbit of a labeled tournament under a nontrivial finite perfect image of the horned-sphere exterior group. It is sharp over all tournaments, not at every Hamilton-path count. Write H(T) for the number of directed Hamilton paths, the count in [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). The [p and 7p reduction and source-selection problem](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/holes_neutral_core_20261116/CORE.md) ask for strong witnesses, not just ordinal products.

## Exact dichotomy for the two lanes

For every odd prime p>7:

- **H(T)=p:** every such board is rigid, and its minimum nontrivial perfect relabeling orbit has size **60**.
- **H(T)=7p:** every such board has automorphism group either trivial or C₇. The minimum is respectively **60** or **24**. Below H=175 even the C₇ case is impossible.
- The Paley seven-board attaining eight unrestricted states has H=189=7·27, not 7 times a prime. Its factor of three is compulsory for that 21-element stabilizer.

**Why path counts constrain stabilizers.** An automorphism fixing an ordered Hamilton path fixes every vertex. Thus the automorphism group acts freely on the paths and its order divides H(T). If an automorphism has prime order r, restrict to any orbit of length r. On that orbit it is a translation, so the subtournament has an arc direction given by some nonzero step, which by itself makes a directed r-cycle. The orbit subtournament is strong. Every directed path in an induced subtournament can be extended to a Hamilton path of T, preserving the order of its original vertices: insert each outside vertex at the first path vertex it beats, or append if it beats none. Distinct paths of the subtournament give distinct extended paths. Therefore the [Busch strong-tournament path bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) gives H(T)≥5^((r−1)/3). For r=p≥11 this is strictly larger than 7p (start at 11; the bound grows faster than the linear right side). This removes p from the stabilizer by Cauchy's theorem. For r=7, enumerate the eight skew choices of three nonzero steps from the opposite pairs mod 7. Their path counts are 175 or 189, giving the stronger floor 175.

**Why the state costs are sharp.** A rigid board has orbit size equal to the acting perfect image's order, at least 60. It has at least five sites in these lanes, and A₅ on five of them attains 60. If Aut(T)=C₇, let a generator cycle its moving labels in disjoint seven-cycles. On each cycle identify them with the nonzero vectors of F₂³ so that the generator is multiplication by a primitive element of F₈. Let GL(3,2) act diagonally on those cycles and fix all other labels. Its intersection with Aut(T) is C₇, giving 168/7=24. As in the eight-state and [commutator-exhaustion](https://github.com/eliottcassidy2000/abstract-structures/commit/ae6f198ed0371a0c5143f24a2ea1412b1df31649) calculations, both finite perfect images are available to the exterior group.

Conversely, for any acting nontrivial perfect group P with an orbit of size m and stabilizer of order at most seven, a trivial stabilizer costs at least 60. If the stabilizer has order seven, m is a multiple of four: a nontrivial perfect group has order divisible by four, by Feit–Thompson and the sign of an involution in the regular action, as in the eight-state proof. The value m=4 is ruled out by the induced nontrivial perfect permutation image inside S₄. For m=8,12,16,20, the group orders would be 56,84,112,140. The first and third orders give solvable groups by Burnside's two-prime theorem; the other two have a unique Sylow 7-subgroup and solvable quotient. Thus m≥24. This minimizes over all acting images; no assumption of faithfulness on the board orbit is needed.

## An explicit strong 7p family that attains 24

Take a directed triangle of blocks W→a→B→W, with a a singleton, B a transitive t-vertex tournament, and W the cyclic carousel on seven vertices (steps 1,2,3). The board is strong and retains the rotations of W. A Hamilton path visits W in at most two runs because it needs a between any two successive runs. With one W-run, the outside words are B₀,W,a,B₁ (each of the t named B vertices chooses a side and is sorted within it), and a,B,W, for 2^t+1 choices. With two W-runs they are B₀,W,a,B₁,W, now with B₁ nonempty, for 2^t−1 choices.

The ordered W fillings are 175 for one run and 1,638 for two. The two-run count is six times 175, plus 588 permutations with exactly one backward adjacency: a wholly directed order can split at any of six cuts; a single bad adjacency forces the cut. Hence
```
H(T_t)/7 = 259·2^t − 209.
```
At t=2 and 10 the quotients 827 and 265007 are prime (exact trial division). Both are actual strong 7p witnesses with 24-state monodromy. Replacing the carousel by Paley gives 189 one-run and the same 1,638 two-run fillings, hence H/7=261·2^t−207=9(29·2^t−23), always composite for t≥1. So changing the seven-board can remove the three-divisibility obstruction without removing its rotation symmetry. Infinitely many primes in the carousel family are not asserted, and this family does not solve source selection for general p or 7p.

## The golden quintic and the 4-to-5 threshold

The exact common threshold is about **permutation groups**. Below five vertex labels every permutation group is solvable; a perfect image of the exterior is trivial. At five labels A₅ acts, is nonabelian simple, and its action can be seen by relabeling. Compare the archived [golden trace quintic D₅(X)−3](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md): its splitting group is the solvable affine group F₂₀, so every homomorphism from the perfect exterior group into it is trivial. For an irreducible nonsolvable quintic the splitting group contains A₅ (it is A₅ or S₅), so such a nontrivial action exists. This is a group test, not a root formula or a statement about Galois representations of the sphere.

The [six packets of four regular five-boards](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/golden_quintic_recursive_colors_20261203/PACKET.md) are indexed by the six Sylow-five subgroups of A₅. A₅ moves the six packets transitively; the golden F₂₀ preserves one. At the same time every individual board in all six packets has H=15: the scalar path count cannot detect the packet action. In the golden trace color recursion, applying D_k keeps the five labels distinct exactly for 5 not dividing k. These are genuine finite distinctions; they do not imply a new Hecke zero-free region, a uniform p/7p rule, or an ambient wild embedding of a tournament. In particular the earlier five-vertex intrinsic flag-loop/cut collision is a separate statement from this permutation threshold.

## Exact replay

```js
const assert=(b,m)=>{if(!b)throw Error(m)};
function defectCounts(step){
 const a=Array(7).fill(0);
 function f(last,seen,d){
  if(seen===127){a[d]++;return}
  for(let j=0;j<7;j++)if(!(seen>>j&1))
    f(j,seen|1<<j,d+Number(last>=0&&!step.includes((j-last+7)%7)));
 }
 f(-1,0,0);return a;
}
const cal=defectCounts([1,2,3]),pal=defectCounts([1,2,4]);
assert(cal[0]===175&&pal[0]===189,'seven-clocks');
assert(6*cal[0]+cal[1]===1638&&6*pal[0]+pal[1]===1638,'two-run counts');
for(let mask=0;mask<8;mask++){
 const S=[1,2,3].map((x,j)=>mask>>j&1?7-x:x);
 assert([175,189].includes(defectCounts(S)[0]),'cyclic seven census');
}
function hp(n,fn){
 const N=1<<n, ds=new Float64Array(n*N);
 const bits=Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>k).filter(k=>k!==j&&fn(j,k)).reduce((x,k)=>x|1<<k,0));
 for(let j=0;j<n;j++)ds[(1<<j)*n+j]=1;
 for(let m=1;m<N;m++)for(let p=m;p;p&=p-1){let j=31-Math.clz32(p&-p),v=ds[m*n+j];if(v)for(let q=bits[j]&~m;q;q&=q-1){let f=q&-q;ds[(m|f)*n+31-Math.clz32(f)]+=v;}}
 let sum=0;for(let j=0;j<n;j++)sum+=ds[(N-1)*n+j];return sum;
}

function blow(t,S){
 const col=i=>i<7?0:i===7?1:2;
 return hp(8+t,(i,j)=>col(i)!==col(j)?(col(j)-col(i)+3)%3===1:
   i<7?S.includes((j-i+7)%7):i<j);
}
for(let t=1;t<=6;t++){
 assert(blow(t,[1,2,3])===7*(259*2**t-209),'carousel family');
 assert(blow(t,[1,2,4])===7*(261*2**t-207),'Paley family');
}
const pprime=n=>{if(n<2n)return false;if(n%2n===0n)return n===2n;
 for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true;};
const hits=[];
for(let t=1;t<=32;t++)if(pprime(259n*(2n**BigInt(t))-209n))hits.push(t);
assert(hits.join() === '2,10','prime witness sweep');
assert(7*827===5789 && 7*265007===1855049,'heights');
console.log({carousel:cal[0],paley:pal[0],twoRun:1638,hits});
```
