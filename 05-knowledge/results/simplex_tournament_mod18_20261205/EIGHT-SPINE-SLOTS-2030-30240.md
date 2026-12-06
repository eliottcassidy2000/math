# Eight spine slots: 2,030 blue lines, 30,240 Petersen boards

Use two tournament views on the same nine ordered vertices 0,...,8. A matrix position (i,j), i<j, describes chord (i,j+1) in the first view; the transposed position describes it in the second. The eight diagonal slots are their common spine comparisons (i,i+1). A physical line has complementary chord bits and, in its original Hamiltonian frame, a uniformly forward spine. The full matrix has 56 chord cells but only 28 independent chord bits on an actual line. Diagonal assignments other than uniform belong to the larger common-spine model.

## The spine is a unique certificate, not overhead

For two tournaments T,U on the same labels let E be the simple graph of edges on which T and U agree. Independently cut-switch the two tournaments. Their relative agreement changes by the cut of the symmetric difference of the two switch sets. Thus T,U can be framed as complementary tilings if and only if the Seidel switching class of E contains a spanning path P. For sufficiency, realize the relative cut using one tournament; they now agree exactly on P. A simultaneous cut orients P from one chosen end to the other: prescribe the switch bits successively along the path. This simultaneous cut is unique modulo the all-ones assignment, as P is connected.

**Path rigidity theorem.** There is at most one undirected spanning path in a switching class on n>=8 vertices. More generally, if two simple graphs have maximum degree d and are Seidel switches of each other, they are equal for n>=4d+1. Indeed, on the smaller cut shore of size s, the sum of the two cross degrees of each vertex is n-s, whereas it is at most 2d. For two paths this rules out n>=9. For n=8 only a 4|4 cut survives this inequality, but it toggles 16 edges and the paths have at most 14 edges between them. At n=7 the threshold is sharp: the path 0-1-2-3-4-5-6 and its switch across the even/odd cut, 4-1-6-3-0-5-2, are distinct spanning paths.

At odd n, a cut represented by its even shore S changes the odd-degree vector by exactly 1_S (each vertex in S gains n-s toggled neighbors, each vertex outside S gains s). For each possible endpoint pair {a,b}, switch E on the set of coordinates where its odd-degree vector differs from 1_{a,b}, then check whether the result is a spanning path. On nine sites there are just 36 trials and at most one successful path. Any subsequent directed frame has just the two spine orders. This is a synchronized test on *aligned* labels; it does not solve how to align two unlabeled tournaments.

## A literal six-to-one map to the Petersen 30,240

There are 9!/2 = 181,440 path switching classes on nine labeled points, by rigidity. Add one fixed tenth point. Use the Petersen model whose sites are the pairs of five letters, adjacent when disjoint. Its mark is the pair 01. The five maximal independent four-sets recover the five letters as stars, so the automorphism group is exactly S5; fixing 01 leaves H=S2 x S3 of order 12. Thus the labelled graphs on the ten labels form a transitive S9-set of size 9!/12 = 30,240 (the mark is a fixed label, not a new choice for each graph).

The Petersen involution (01)(23) fixes the mark and the pair 23 and swaps four other pairs. Put those other pairs in opposite positions of a nine-site order, for example:
    02,03,04,24,23,34,14,12,13.
Reversal is now an automorphism of the pointed Petersen graph. Transport that marked graph along either order of a recovered path P. The result is independent of the end chosen, S9-equivariant, and onto. Each Petersen has six preimages. In group notation it is S9/C2 -> S9/H, using an actual inclusion of stabilizers, not just a quotient of two numbers. There is no equivariant section since H cannot fix a path. In fact the three involutions of the needed type in H are precisely products of the swap of 01 and one of the three transpositions of the other letters. The centralizer of reversal on nine letters has order 2^4 * 4!, so the number of equivariant maps is 3*384/12=96; the construction exists but the data do not single out one map.

This is a different six-to-one map from the [Petersen sextet partition](../moore_30240_two_center_function_20261203/PETERSEN_SEXTETS.md): that one sends Petersen boards to their sextets, not nine-path addresses to Petersen boards. The six orbit families of H=9 and H=31 in the [other 30,240 census](../30240_jacobian_moore_forced_balance_20261203/README.md) are different again. No Moore degree-57 assumption enters any of these path-address counts.

## The 2,030 on a real deletion chart

In [THM-4951](../../../01-canon/theorems/THM-4951-packing-number-lines-tight-boundary-staircases.md), order eight has 2,048 blue lines; 2,030 have two vertex-disjoint directed triangles on each side, 17 have packing profile (1,2), and one has (0,2). Blue means reflection of the fixed order fixes the chord bits. Ask which of those lines have a blue extension to order nine when the new site is appended. Reflection on nine, composed with reflection on its first eight, sends each chord (i,j) in the first eight to (i+1,j+1), with the same bit. Thus a qualifying tiling is constant on each chord span, including the newly exposed end of every old span. Conversely span-constant bits are fixed by both reflections. This argument works for every n with the right end appended.

At eight there are six independent span bits, so 32 old blue lines qualify; either bit on the single new span 8 extends each of them to nine. The finite replay gives exactly 30 with (2,2), one (1,2), and one (0,2). Thus exactly 30 of the 2,030 lift in this fixed frame, giving 60 blue lines of order nine; not all of these need the same order-nine packing profile. On restricting across both stages to seven consecutive vertices, among the 32 possible individual span words at order seven there is exactly one with H=31 (the full staircase) and none with H=9. This does not say the other rigid H=31 classes have no other kinds of extensions. It shows why an all-purpose passage between the two old censuses needs more than compatible reflection.

## Turning the eight shared comparisons into controls

On three consecutive spine sites i,i+1,i+2, exactly one sheet gets a directed triangle if the two spine bits agree, because the chord has opposite signs in the two sheets. Neither gets a triangle if the spine bits disagree. Let W be the enabled starts, and p(W) the maximum number spaced at least three apart. Then nu(T)+nu(U)>=p(W): pick that many disjoint enabled windows and assign each to the sheet in which it is a triangle. This is a lower bound and makes no claim about longer chords or sharpness for each diagonal.

On the 256 eight-bit diagonals the certified totals p=0,1,2,3 occur 2,46,176,32 times. The 32 with p=3 are exactly the diagonals satisfying d0=d1, d3=d4, d6=d7, because three length-three windows must occupy all nine sites. The two p=0 diagonals alternate. The 8 spine bits can also be prescribed arbitrarily by one common cut without changing the agreement graph, so this packing certificate is genuinely a property of the chosen representatives, not of just their switching class.

## Minimal replay

In the following JavaScript, f(i,j) gives a backward comparison for i<j. Fix span 2 to 0 when taking one representative per complement line.

```js
function test(n, f){let a=Array(n).fill(0), ts=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) if(f(i,j))a[j]|=1<<i;else a[i]|=1<<j;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(((a[i]>>j&1)===(a[j]>>k&1))&&((a[j]>>k&1)!==(a[i]>>k&1)))ts.push((1<<i)|(1<<j)|(1<<k));
let pk=new Uint8Array(1<<n);for(let s=1;s<1<<n;s++)for(let h of ts)if((s&h)===h)pk[s]=Math.max(pk[s],1+pk[s^h]);let dp=new Int32Array(n*(1<<n));for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++){let v=dp[s*n+i];if(v)for(let j=0;j<n;j++)if((a[i]>>j&1)&&!(s>>j&1))dp[(s|1<<j)*n+j]+=v;}return [pk.at(-1),dp.slice(-n).reduce((a,b)=>a+b,0),ts.length];}
for (const n of [7,8,9]) {
  let pack = {}, special = [];
  const add = (o,k) => o[k]=(o[k]||0)+1;
  for(let w=0; w<1<<(n-2); ++w) {
    const f=(i,j)=>j-i>=2 && (w>>(j-i-2)&1);
    const g=(i,j)=>j-i>=2 && !f(i,j);
    const a=test(n,f);
    if(a[1]===9||a[1]===31)special.push([w,a[1]]);
    if(!(w&1))add(pack,[a[0],test(n,g)[0]].sort().join(','));
  }
  console.log(n,pack,special);
}
const count=[0,0,0,0];
for(let w=0;w<256;w++){
  let next=0,p=0;
  for(let i=0;i<7;i++)
    if(i>=next&&(w>>i&1)===(w>>(i+1)&1)){p++;next=i+3;}
  count[p]++;
}
console.log(count);

```
