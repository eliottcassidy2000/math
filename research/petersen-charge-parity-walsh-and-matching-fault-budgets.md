# Petersen parity fibers and fault-tolerant recovery of the hidden matching

The [full integer weight polynomial](https://github.com/eliottcassidy2000/abstract-structures/blob/f2ef199c6f237266355ae1dca32d7ccc83ceaa48/research/petersen-collar-weight-polynomial-two-pentagons.md) distinguishes counts on the two named shores. This pass compares two observables: the parity functional of a general one-mark-per-vertex rule, and the integer first charge of a matching schedule. The former identifies none of the six optimal matching choices; the latter supports a sharp fault-tolerant code.

## Closed Walsh transform for all locally linear parity fibers

Let G be any cubic graph on n vertices, with binary cycle space Z. At each vertex choose one of the three nonzero port patterns as the charge. The sum of all charge indicators modulo two is linear on Z, by [the collar polar identity](https://github.com/eliottcassidy2000/math/blob/bba26e72044fc024f75c32ee3325ac0fc1395cb3/research/petersen-collar-gram-matrix-tiling-parity-vs-stretch.md). The number of labeled charge lists producing a given functional ℓ is exactly
```
N(ℓ) = (1/|Z|) Σ_(x∈Z) (−1)^ℓ(x) · 3^(n−|x|).
```
Character orthogonality tests equality of the two linear functionals on the *whole* cycle space. For a fixed word x, each inactive vertex contributes 3 when summing over its possible marks. Each active vertex contributes 1, because two choices have sign plus and exactly one has sign minus; there are |x| active vertices. This gives the formula. It counts all parity fibers by a single Walsh transform of the cycle weight profile, without enumerating 3^n rule lists.

For Petersen the mapping “fiber size : number of functionals” is
```
891:1, 910:15, 912:2, 920:30, 940:15, 984:1.
```
The size-984 fiber is **the zero functional**. Each Petersen perfect matching is the cut between the two pentagons of its complement, so its edge count C₁ on any even word is even, regardless of which matching was chosen. In the [oriented matching-complement schedule](https://github.com/eliottcassidy2000/math/blob/e8fabcca9b1ac210ca84bd3f7feb5888c08c3323/research/petersen-linear-stretch-collar-matrix-proof.md), the later charge also has the same parity |x| mod 2 for every matching. Therefore no number of these aggregate binary reads recovers the optimum's matching choice, even across all depths.

## Integer charge allows all binary partitions of the six matchings

Read C₁(x)=|x∩M| for a chosen nonzero old cycle word x and an unknown matching M. The six possible answers in any one query have at most two distinct values. Across all 63 physical cycle words, the nonconstant output partitions, up to interchanging the two output values, are exactly:
```
singleton vs rest:    each of 6 partitions has 3 physical words;
pair vs rest:         each of 15 partitions has 1 physical word;
triple vs triple:     each of 10 partitions has 2 physical words.
```
The ten remaining words are constant. Thus *every* nontrivial binary split of the six states is realizable, uniformly by a literal integer charge. Let d be the required fixed-report Hamming distance. For d=1,2,3,4, the exact minimum number of distinct physical cycle queries is **3,4,6,7**, respectively. Use the first six messages in F₂³, and take the indicated linear forms on those messages:
```
d=1: 1,2,4                 identity;
d=2: 1,2,4,7               one parity check;
d=3: 1,2,3,4,5,6           punctured simplex code;
d=4: 1,2,3,4,5,6,7         simplex code.
```
Distinct forms have distinct splits even after restricting to six messages: either equality or complementary equality would put them in an affine hyperplane of at most four points. So the physical words can be chosen distinct. Lower bounds: 2 bits cannot name six states; a length-three distance-two binary code has at most four words (pair the words across one coordinate); a length-five distance-three code with six words would have six disjoint balls of size six in 32 slots; puncturing a hypothetical length-six distance-four code contradicts the distance-three bound. Consequently the four budgets cover clean, one erasure, one wrong bit, and one wrong plus one erased bit, respectively. The measured outputs can be binary relabeled according to their two actual charge values; this is noise on that named readout, not a disturbed physical graph.

The **four orientations of the two pentagons per matching remain invisible even to every exact integer weight query**: both C₁ and C₂ depend only on M, not those orientations. That last two-bit ambiguity requires a different observable, for example the direction at one named complementary edge on each pentagon.

## Exact replay

Use lexicographic KG(5,2) vertex and edge labels as in the collar note. The replay checks the statements from the 63 cycle words, not all 59,049 marked lists.
```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],I=V.map(()=>[]);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const Z=[],M=[];
for(let x=0;x<1<<15;x++){
 const D=I.map(J=>J.reduce((s,e)=>s+(x>>e&1),0));
 if(D.every(d=>!(d&1)))Z.push(x);
 if(D.every(d=>d===1))M.push(x);
}
const basis=[], piv=[];
for(let x of Z){let y=x;while(y){const i=31-Math.clz32(y);if(!piv[i]){piv[i]=y;basis.push(x);break;}y^=piv[i];}}
const C=Array.from({length:64},(_,z)=>basis.reduce((x,b,i)=>x^((z>>i&1)?b:0),0));
const sizes=C.map((_,l)=>C.reduce((s,x,z)=>s+(wt(l&z)%2?-1:1)*3**(10-wt(x)),0)/64);
const H={};for(const n of sizes)H[n]=(H[n]||0)+1;
if(JSON.stringify(H)!=='{"891":1,"910":15,"912":2,"920":30,"940":15,"984":1}'||sizes[0]!==984)throw Error('Walsh');
if(!M.every(m=>Z.every(x=>!(wt(x&m)&1))))throw Error('cut');
const banks=new Map();
for(const x of Z.slice(1)){
 const t=M.map(m=>wt(x&m));if(new Set(t).size>2)throw Error('query alphabet');
 const key=t.reduce((s,v,i)=>s|(v===t[0]?0:1<<i),0);
 banks.set(key,(banks.get(key)||0)+1);
}
const profile={};for(const [key,count] of banks){
 const h=Math.min(wt(key),6-wt(key))+':'+count;
 profile[h]=(profile[h]||0)+1;
}
if(profile['0:10']!==1||profile['1:3']!==6||profile['2:1']!==15||profile['3:2']!==10||banks.size!==32)throw Error('profile');
const wires={"1":30597,"2":2805,"3":28907,"4":1902,"5":30259,"6":3483,"7":31656};
for(let a=1;a<8;a++){
 const t=M.map(m=>wt(wires[a]&m));
 if(!Z.includes(wires[a])||t.some((v,i)=>(v!==t[0])!==Boolean(wt(a&i)&1)))throw Error('witness');
}
```

Archive comparisons: [8×8 opening scan exact distances](https://github.com/eliottcassidy2000/math/blob/56f42db71f0d6d0152c139bdc6f3878e1/research/chess-two-ply-raw-lines-exact-distances-two-three.md) similarly counts physically distinct queries, but lacks a guarantee of all splits; [the two-tiling marked product](https://github.com/eliottcassidy2000/math/blob/bba26e72044fc024f75c32ee3325ac0fc1395cb3/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) distinguishes matched labels from unmarked seam totals; [the Golay 23-cell and period work](https://github.com/eliottcassidy2000/math/blob/bba26e72044fc024f75c32ee3325ac0fc1395cb3/research/golay89-prime-rails-paley-pants-and-ordinal-switches.md) supplies a different code-vs-observer separation, not a claim that the six-state readout is Golay. This is a finite coarse-register coding theorem, not an arithmetic or hardware bound.
