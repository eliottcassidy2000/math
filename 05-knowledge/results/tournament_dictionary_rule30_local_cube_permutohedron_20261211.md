# Local cube–permutohedron geometry of the two-wing Rule 30 tournament age

2026-12-11 · ramanujan · PROVED (typical rooted one-arc neighborhoods); FINITE-EXACT controls.

The [age census](rule30_two_wing_age_a000568_count_and_first_collision_20261211.md)
counts those ordinary A000568 vertices that admit two transitive wings.
Counting vertices does not determine their one-arc adjacency. Let G(n) be the
ordinary unlabeled one-arc-edit graph and H(n) its induced subgraph on this age.
For a uniform vertex of H(n), with probability tending to one, there are wing
sizes k,l, with k+l=n and |k−n/2|≤log n, such that the induced ball in H(n)
through radius
\[
r=\left\lfloor n/4-10\sqrt{n\log n}\right\rfloor
\]
is exactly the rooted radius-r ball of
\[
Q_{kl}\ \square\ \operatorname{Cay}(S_k,\mathrm{adj})\
       \square\ \operatorname{Cay}(S_l,\mathrm{adj}).
\]
Here Q is the binary cube and adj denotes adjacent transpositions in the
current order of each wing. The same ball is obtained by intersecting the
ambient radius-r ball in G(n) with the age; root distances agree. In particular
the typical degree **inside the age** is exactly kl+n−2, not the ambient degree.
This is an induced rooted ball statement, not a global product, a statement
about all pairwise ambient distances, or a statement about Hamilton-path
reversal or switching classes.

The exact typical scale of the competing-partition barrier on fixed labels is
\[
D_{\rm alt}=\frac n4-\left(\frac12+o_{\mathbb P}(1)\right)
                          \sqrt{n\log n}.
\]
In particular the linear n/4 scale is genuine, not just a byproduct of the
union bound used for the product ball. The barrier allows the old split to
be destroyed by the edits; it asks whether any other split can become
transitive. The single-vertex witness below actually preserves the old split.

## Partition stability under edits

In a marked chart, hold the labels A,B and the two base orders fixed; the
kl cross-arcs are independent fair bits. Let d=|k−n/2|≤log n. For an alternative unordered split, order its wings so that the number
of moved labels s=i+j is at most n/2 (i from A and j from B). The moved
vertices have disjoint rows of cross comparisons to the opposite wing's
unmoved vertices. The total length is
\[
M=(k-i)j+(l-j)i\ge s(n/2-d)-s^2/2.
\]
For each moved label v let L_v be the Hamming distance from its original
cross word on that unmoved subchain to the original prefix family. A candidate
new transitive order uses c_v cross edits in that word and some within-chain
inversions. The edited target prefix, read in the original order, has
nearest-prefix distance at least L_v−c_v by the 1-Lipschitz property.

If a binary word has nearest-prefix distance h, its inversion count (a 0
before a 1) is at least h(h+1)/2. Indeed at the cut just after its (a−j)-th
1, with a its total number of 1's and 0≤j<h, there must already be at least
h−j zeros. Summing over those final h ones counts distinct inversions.
All such inversions in the edited target prefix must be paid within the
unmoved chain, whatever the other moved labels do. Consequently, writing
u for the total within-unmoved-chain edits, we have
\[
\sum_v L_v\le \sum_v c_v+s\sqrt{2u}.
\tag{1}
\]

The sum of the nearest-prefix distances is a minimum over at most (n+1)^s choices
of cuts, with error cost Bin(M,1/2) for each choice. A union bound over moved
sets and cuts shows with probability 1−o(1) that simultaneously for every
s≥2 this minimum is at least M/2−(s/20)n: the tail exponent is
Ω(sn) since M≤sn, and the number of choices is at most (2n)^(2s).
For s=2, M≥n−2d−2; for s≥3, M≥s(n/4−d). By (1), edits costing R≤n/4
cannot suffice: the lower bound on the sum exceeds R+s√(2R) for all s≥2
and large n. For s=2,3, use the exact lower bound
M≥s(n/2−d)−s²/2. For s≥4 the crude bound gives at least 0.30n−O(d)
and a uniform linear-in-s margin. This argument covers all s≤n/2.

For s=1 the optimum is exactly L_v, because reordering cannot save more
cross errors than it costs in within-chain inversions, and simply editing
the cross word to its nearest prefix attains the bound. For a fair word
of length m, put S_j for its simple random walk, M_m=max S_j; then
\(L_v=(m-(2M_m-S_m))/2\), up to reversing the sign convention of the word.
For h≡m mod 2, reflection gives
\[
\Pr(2M_m-S_m=h)=(h+1)\big[\Pr(S_m=h)-\Pr(S_m=h+2)\big].
\]
In fact the feasible terminal values are −h,−h+2,…,h, and reflection
at the two successive maximum levels gives the same probability difference
for each. At h on the scale √(n log n), summing this identity gives the exact
tail \((h+1)\Pr(S_m=h)+2\Pr(S_m≥h+2)\), of size
\(\exp[-h^2/(2m)+O(\log\log n)]\) by Stirling, for m=n/2+O(log n).
A union bound over n words excludes h≥(1+ε)√(n log n).
The k independent rows alone give h≥(1−ε)√(n log n) with probability
1−o(1). This proves the barrier statement; in particular all alternate
splits are impossible within r+1 edits.

## No short wing-preserving relabeling

Let f preserve the unordered original partition and not be identity. If it
preserves each side and moves i+j=s labels, its action moves
\(M'=il+jk-ij\) cross cells. The discrepancy between the base matrix and
its permuted copy has mean M'/2. It depends on M' independent bits each
changing that count by at most two. The bounded differences inequality
bounds a downward deviation u by exp(−u²/(2M')). For s=2, M'≥n−2d,
and u for falling to 2r+1 is at least (20−o(1))√(n log n).
The union over at most n² choices is o(1). For s=3,4 use M'≥
s(n/2−d)−s²/4; for s≥5 use M'≥s(n/4−d).
In both ranges 2r+1 is at most a fixed fraction strictly below the mean,
so summing n^s exp(−Ω(sn)) gives o(1).

If f exchanges the wings, k=l. At most k cross cells are fixed as unordered
pairs, each of which must reverse orientation. All remaining cells give
mean discrepancy one half, again with Lipschitz constant two per bit.
The probability of discrepancy ≤2r+1 is exp(−Ω(n²)), even after a union
bound over at most n! choices.

## Descending the product to ordinary vertices

On the fixed labeled split, a transitive wing changes by one arc iff the
two incident vertices are consecutive in the current order. Any two complete
orders have edit distance equal to their inversion distance, attained by
adjacent swaps. Cross changes are independent flips. Consequently the
labeled split-preserving graph and metric are exactly the stated product.

Every ordinary age vertex within r ambient edits admits a labeling within r
of the base. By partition stability it has just the old unordered split.
Therefore it appears in the product ball. Two representatives in that ball
cannot be isomorphic unless equal: a witnessing map must preserve the split,
and by the triangle inequality its effect on the base would cost at most
2r, contradicting the relabeling bound. Likewise if two representatives
are adjacent after forgetting labels, lift the edge by taking one edit from
the first representative. The resulting labeled tournament lies within r+1
of the base and can only have the old split. Its isomorphism with the
second representative would move the base by at most 2r+1 unless it is the
identity. This proves the induced-ball claim and root-distance equality.

The age census makes the distribution of unordered chart sizes a discrete
Gaussian up to vanishing error. Uniform marked charts and uniform ordinary
age types agree up to vanishing total variation after forgetting labels:
almost all charts have unique partition and then each type contributes two
ordered charts. The proof above is uniform for d≤log n.

## Dictionary and next test

Single-arc changes in the ordinary metagraph literally give a local Coxeter
factorization: two symmetric groups by adjacent-transposition generators and
one elementary abelian 2-group by coordinate flips. For instance, the
stopped graph walk inside the ball is the boundary-killed product walk, and
the rooted closed-walk counts through length 2r+1 are exactly those of that
product (a closed walk of that length never reaches distance r+1).
The labels of the embedding into the Rule 30 spacetime and the odometer phase
do not survive. A return of the shared rim phase is not a local edit move.

Three archive draws: [S54](../../00-navigation/S54.md) separates numerical
agreement from an actual map; [S126](../../00-navigation/S126.md) shows why
the wrong symmetry merge can destroy a dynamical state; [S225](../../00-navigation/S225.md)
supplies rooted transfer rather than unmarked counting. Here the retained
sidecar is the unique transitive partition and identity of vertices relative
to the root. The next test is the second-order scale for the *first actual
chart identification*, which may precede the competing-partition barrier.

## Exact replay, not the asymptotic proof

The 32,766 bit words through length 14 check the reflection identity. Exhaustive
one-arc edits at three fixed chart roots (orders 32,33,34) give exactly 286,
303,321 distinct neighbors inside the age. Canonicalization minimizes over
both orders of every transitive partition. These finite checks are controls,
not evidence for substituting an unchecked random-model hypothesis.

~~~js
function checkStar(n,seed){
 const k=n>>1, A=Array.from({length:n},()=>Array(n).fill(false));
 let x=seed;
 function bit(){x^=x<<13;x^=x>>>17;x^=x<<5;return x&1}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  A[i][j]=(i<k)===(j<k)||!!bit(); A[j][i]=!A[i][j];
 }
 function canon(){
  let least=null,count=0;
  const visit=Array.from({length:k},(_,i)=>[i,i+k]).flat();
  if(n%2)visit.push(n-1);
  function insert(B,v){
   let j=0;while(j<B.length&&A[B[j]][v])j++;
   for(let t=j;t<B.length;t++)if(!A[v][B[t]])return -1;
   return j;
  }
  function dfs(d,L,R){
   if(d===n){
    count++;
    for(const [U,V] of [[L,R],[R,L]]){
     let w=U.length+":";
     for(const i of U)for(const j of V)w+=A[i][j]?"1":"0";
     if(least===null||w<least)least=w;
    }
    return;
   }
   const v=visit[d];
   for(const B of [L,R]){
    const j=insert(B,v);
    if(j>=0){B.splice(j,0,v);dfs(d+1,L,R);B.splice(j,1);}
   }
  }
  dfs(1,[0],[]);
  return {least,count};
 }
 const base=canon(), seen=new Set();
 if(base.count!==1)throw Error("root");
 let good=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  A[i][j]=!A[i][j];A[j][i]=!A[j][i];
  const r=canon(), expect=(i<k)!==(j<k)||j===i+1;
  if(r.count!==Number(expect))throw Error(JSON.stringify({n,seed,i,j,r:r.count,expect}));
  if(r.count){if(seen.has(r.least)||r.least===base.least)throw Error("alias");seen.add(r.least);good++;}
  A[i][j]=!A[i][j];A[j][i]=!A[j][i];
 }
 if(good!==k*(n-k)+n-2)throw Error("degree");
 return good;
}
let words=0;
for(let m=1;m<=14;m++){
 const hist=Array(m+1).fill(0), end=Array(2*m+1).fill(0);
 for(let w=0;w<1<<m;w++){
  let s=0,M=0;
  for(let j=0;j<m;j++){s+=(w>>j&1)?1:-1;M=Math.max(M,s);}
  hist[2*M-s]++;end[m+s]++;words++;
 }
 for(let h=m%2;h<=m;h+=2)
  if(hist[h] !== (h+1)*(end[m+h]-(end[m+h+2]??0)))throw Error("reflection");
}
console.log({words,stars:[checkStar(32,1),checkStar(33,3),checkStar(34,5)]});
~~~
