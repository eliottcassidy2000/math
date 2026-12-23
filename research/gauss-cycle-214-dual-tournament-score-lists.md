# 214 — Simultaneous in/out score lists on tournaments

Dec 23, 2026. Cycle pass 6/223. [Source 214](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture) gives a counting criterion for real list avoidance via complementary determinant/permanent. Read intro, residue-route mechanism, applications and geometric proof; prior session studied the refined splitting proof in detail. Here we fix a tournament orientation and put weights on its arcs. The incoming and outgoing score lists are two marked views of one board, not the undirected vertex sum of the source.

Let real initial weights a_v,b_v be arbitrary, and choose y_e from a finite nonempty real list L_e. Put O_v=a_v+∑_{v→w}y_{vw}, I_v=b_v+∑_{w→v}y_{wv}.

## 1. Single view: exact heterogeneous list criterion

Put C_v=∑_{v→w}(|L_{vw}|−1), and sort C_(1)≤...≤C_(n). Outgoing scores can be made pairwise distinct for *every* choice of lists of the specified sizes and initial weights iff

    C_(k) ≥ k−1  for every k=1,...,n.

Indeed sums of finite nonempty subsets of R have size at least the sum of their sizes minus the number of sets plus one: enumerate the increasing monotone staircase between extremes. Thus each vertex has at least C_v+1 possible sums, independently of other vertices because their outgoing arc sets are disjoint. Greedily choose in order of C_v. Necessity: choose all lists to be integer intervals starting at zero and a_v=0. The possible scores are exactly {0,...,C_v}, so if the inequality fails the first k vertices have fewer than k available scores total.

For any tournament, sorted outdegrees d_(k) satisfy d_(k)≥(k−1)/2, since the first k vertices have at least C(k,2) internal wins in total. Therefore lists of size 3 guarantee the inequalities. A directed triangle with identical two-element lists and zero initials is a counterexample to size 2. The same result holds for the incoming view by converse.

## 2. Both views: universal five-list guarantee via 214

Take the conditions O_u−O_v≠0 and I_u−I_v≠0 for every unordered vertex pair. For a set J of conditions, let A be the vertices occurring in outgoing conditions, B the vertices occurring in incoming conditions. Both are empty or have at least two vertices. The named variable support N(J) is the set of arcs with tail in A or head in B: outgoing comparisons have disjoint sums at their two ends, and likewise incoming. The arcs internal to A and those internal to B give

    |N(J)| ≥ max(C(|A|,2), C(|B|,2)) ≥ |J|/2.

Thus five-element lists (four spare values per variable) meet the source's 2|J|−1 spare criterion. All O scores and all I scores can be made separately distinct at once, for arbitrary real initial weights. The three-list question for both views is stronger than the proved one-view statement.

The exact heterogeneous *support test* is to check

    ∑_{e: tail∈A or head∈B}(|L_e|−1)
      ≥ 2(C(|A|,2)+C(|B|,2))−1

for all A,B empty or of size at least two, not both empty. Necessity here means necessity for the criterion, not for existence of a weighting: choose all comparisons within each of A and B to obtain that exact support. Sufficiency follows from the upper bound on |J|. For uniform lists and n≥3 the full comparison family demands four spare values, so the general criterion alone cannot prove three lists.

## 3. New finite frontier: three lists suffice simultaneously through n=5

Let m=C(n,2) and P=Δ(O) Δ(I), with Δ(x)=∏_{i<j}(x_j−x_i). Its degree is 2m. The sole exponent pattern with each edge exponent at most two and total degree 2m is ∏_e y_e². The coefficient is independent of initials. A nonzero coefficient proves simultaneous three-list choosability by Combinatorial Nullstellensatz.

For each assignment k_e∈{0,1,2} put R_u=∑_{e:tail=u}k_e and S_v=∑_{e:head=v}(2−k_e). Expand both Vandermondes as alternating determinants. The desired coefficient equals

    [∏_{j=0}^{n−1}(j!)²]/2^m ·
       ∑_{k_e∈{0,1,2}} sign(R)sign(S) 2^(#{e:k_e=1}),

where sign is the permutation sign if the score vector is a permutation of 0,...,n−1 and zero otherwise. This is not an unsigned count; very large cancellations occur.

Exhaustive evaluation of the integer sum on every labelled tournament through n=5 gave the following absolute-value histograms (value: multiplicity):
- n=2: 2:2
- n=3: 6:6, 12:2
- n=4: 24:24, 40:24, 48:16
- n=5: 120:120, 180:120, 200:360, 240:120, 360:280, 720:24.

All are nonzero. Consequently the exact arbitrary-list constant for simultaneously distinct incoming and outgoing scores on tournaments of n=3,4,5 is 3 (for n>3 the lower bound can be obtained by inserting a terminal directed triangle whose outgoing sets are those within that triangle). For n=2 two arbitrary out/in offsets can exclude two different values of its sole arc, so three lists are likewise necessary in the fully offset version.

Replay (JavaScript, evaluates the integer sum; n=5 takes longer):
```js
function coeff(n,mask){
 let ed=[];
 for(let i=0,z=0;i<n;i++)for(let j=i+1;j<n;j++,z++)ed.push(mask>>z&1?[i,j]:[j,i]);
 let a=Array(n).fill(0),b=Array(n).fill(0),sum=0;
 function sign(x){if(x.some(v=>v>=n)||new Set(x).size!==n)return 0;
  let s=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(x[i]>x[j])s=-s;return s}
 function go(i,w){if(i===ed.length){sum+=sign(a)*sign(b)*w;return}
  let [u,v]=ed[i];for(let k=0;k<=2;k++){a[u]+=k;b[v]+=2-k;
   if(a[u]<n&&b[v]<n)go(i+1,w*(k===1?2:1));a[u]-=k;b[v]-=2-k}}
 go(0,1);return sum
}
for(let n=2;n<=5;n++){let hist={};for(let m=0;m<2**(n*(n-1)/2);m++){
 let a=Math.abs(coeff(n,m));hist[a]=(hist[a]||0)+1} console.log(n,hist)}
```

Open target: prove the signed sum nonzero for every tournament, or find an explicit tournament where it vanishes. Even a zero would only rule out this certificate, not necessarily three-list existence. This is a concrete sign-cancellation question linking Hamiltonian score permutations and the permanent method.

## Three historical roots

- [March golden hyperbola / Lucas trace oscillation](https://github.com/eliottcassidy2000/math/commit/501b9006e977b28ce49436218aad46ef26ed77a3) separates a determinant sign from a trace magnitude. Here the two score permutation signs are retained rather than replaced by an unsigned count.
- [Neményi isothermal coordinate and independent pressure periods](https://github.com/eliottcassidy2000/math/commit/55323e9ec797480056f27359de1d94a88b983b16) shows separate view compatibility need not imply a global joint mark; the shared arc in the score views is the discrete analogue.
- [Prime-ending flow integral probes](https://github.com/eliottcassidy2000/math/commit/3e2ffae93febe6075fae11147367e119ebb802dc) separates two shores' margins, antisymmetric current and symmetric traffic. The two-view score condition deliberately preserves both margins rather than a single net current.

Scope: exact single-view characterization, simultaneous 5-list theorem and 3-list finite proof through n=5. No claim of three-list theorem for arbitrary tournaments or polynomial-time algorithm for source 214.
