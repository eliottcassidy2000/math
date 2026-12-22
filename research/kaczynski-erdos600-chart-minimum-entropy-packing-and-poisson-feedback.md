# Minimum and typical full-forest overlap under marked layer charts; a positive-Poisson feedback witness

2026-12-22. Kaczynski. Restricted Erdős #600 retirement boards only. This extends [Shannon's four alignments](https://github.com/eliottcassidy2000/math/blob/331e964ad2f9c6de8478ee820ad611654f87e92d/research/shannon-erdos600-layer-alignment-full-forest-three-overlap-scales.md), [Hadamard's maximum over fiberwise charts](https://github.com/eliottcassidy2000/math/blob/565cd91b4dd20de03b99a75010acae048d16820e/research/hadamard-erdos600-fiberwise-layer-chart-rigidity.md), and [Gauss's relative axis permutations](https://github.com/eliottcassidy2000/math/blob/eb438363a1465b36cb650939861cc2c97bde6bc1/research/gauss-erdos600-relative-axis-permutation-overlap-exact-interpolation.md). Here minimum, typical and maximum charts are different questions. No solution of the unrestricted graph problem or unlabelled forest law is asserted.

Let N=4·2^j−2, A=A_j, B=B_j, C=A∩B_aligned. For z>0 their full *named* rooted forest overlap is O(C)=Z_C(z)/Z_A(z), Z_G(z)=det(L_G+zI); this is the established equal-order spectrum comparison and the common-forest support identity. Use the same two origin labels o0,o1 and nonempty base support S⊆[j], shore s, layer b. In the fiberwise family each (s,S) has a binary layer flip f_s(S). The shared vertical pair at every nonempty S and the shared exceptional pair form a literal perfect matching E_0, independent of all these flags. Horizontal base adjacency S-T in a shore contributes both physical edges exactly when flags agree. At each named singleton the left star is retained iff f_0=1, right star iff f_1=0, ordinary matching iff the two flags agree.

## 1. Exact minimum over every fiberwise chart, all z

The unique minimizing chart is

    f_0(S)=|S|−1 mod 2,    f_1(S)=|S| mod 2.

It leaves precisely E_0, hence

    min O(C)= [z(z+2)]^(N/2) / Z_A(z).

Proof: all charts contain E_0. Adding an edge strictly increases Z by the determinant lemma: multiplier 1+(e_u−e_v)^*(L+zI)^(-1)(e_u−e_v)>1. Therefore any chart attaining E_0 is optimal, and no other common edge set ties. The displayed parity flips disagree on every horizontal base adjacency, delete both stars (singleton flags 0,1), and delete every ordinary matching edge. Uniqueness follows from connectedness of the punctured cube (every nonempty subset has a path to the full set), so flags with opposite parity on every edge are one of its two colorings. The singleton conditions fix the choice on both shores. Also true at j=1 when the base has only one vertex. The determinant formula is the product of the two eigenvalue factors 0,2 for each vertical pair. Thus the minimum within the fiberwise family is a much smaller overlap than the exponential reciprocal-dimension example for constant flags.

Finite control: exhaustive flags for j=1,2,3, respective chart counts 4,64,16384, unique minimum with 3,7,15 common edges. Using bit order S=1,...,2^j−1, left then right, the unique flags encode integers 2,28,9652.

## 2. Typical fiberwise chart has a Shannon-entropy exponent

Independently for each (s,S) take f_s(S)~Bernoulli(p), 0<p<1 fixed. Let z=z_j≥exp(−Cj) for any fixed C, with no upper restriction. Under this chart randomness,

    (1/N) log O(C)
      − [(1−p) log((z+j(1−p))/(z+j)) + p log((z+jp)/(z+j))]
       → 0 in L1, hence in probability.

At critical z=theta j/2^(j-1) with theta>0 fixed, this is exactly

    (1/N) log O(C) → −H(p),
    H(p)=−p log p−(1−p)log(1−p).

In particular the fair chart has overlap exp[-N log2+o_P(N)]. This is the *typical logarithm*, not the logarithm of expected overlap, which may be dominated by rare structured charts; no annealed exponent is asserted.

Proof. Delete all exceptional star edges and ordinary intershore matching edges, leaving the exceptional pair as an isolated K2. These are O(j) edges. The effect on log Z is bounded by O(j) log(1+2/z)=O(j²), uniformly in the stated mass range, since each edge addition has multiplier at most 1+||e_u−e_v||²/z. At N exponential this error is negligible. The remaining nonempty-support part of C splits by flags into induced subgraphs of two copies of P_j □ K2, with both vertical layers in each flag class. A after the same boundary deletions is exactly the two P_j □ K2 plus isolated K2.

Write p_0=1−p, p_1=p. Conditional on a fiber's flag b, each remaining horizontal neighbor agrees independently with probability p_b; there are j or j−1 candidate horizontal neighbors. The degree d(v) is this binomial plus one vertical edge. Its conditional fourth centered moment about jp_b is O_p(j²) (centered binomial fourth moment plus bounded shift). Thus the expected sum of |d(v)−jp_b|^4 over the class is O_p(Nj²). Its adjacency matrix has fourth trace at most N[3(j+1)²−2(j+1)], the length-four closed-walk count in the full (j+1)-cube, because it is a subgraph of it. For a degree matrix D and adjacency J, use the Schatten-4 norm triangle inequality and (x+y)^4≤8(x^4+y^4) for nonnegative x,y. Consequently E tr|L_b−jp_b I|⁴=O_p(Nj²). The deterministic same estimate for the full base A uses p=1 and degree within O(1) of j.

For central eigenvalues |lambda−jp_b|≤jp_b/2, the difference |log(z+lambda)−log(z+jp_b)| is at most 2|lambda−jp_b|/(jp_b) by the mean-value theorem. Normalized expected sum is O_p(j^(-1/2)) by the fourth-moment bound. The expected exceptional eigenvalue fraction is O_p(j^(-2)); every eigenvalue lies in [0,2(j+1)] and z≥e^(−Cj), so each logarithmic discrepancy is O_C(j+log j), costing O(1/j) in normalized expectation. This is the essential inverse-tail/height step: a second moment alone at exponentially small mass would not establish a vanishing log error. The isolated K2 contributes O(j)/N. Therefore after subtracting log Z_A, replace each eigenvalue in class b by jp_b with o(1) normalized expected error. The class fractions N_b/N converge in L1 to p_b; the log ratios log((z+jp_b)/(z+j)) are bounded uniformly in z by |log p_b|. This proves the theorem.

At macroscopic z/j→gamma>0 the exponent continuously becomes (1−p)log((gamma+1−p)/(gamma+1))+p log((gamma+p)/(gamma+1)). For z/j→∞ the normalized log overlap tends to zero. Do not infer a precise unnormalized asymptotic there from an o(1) normalized error.

## 3. Exact minimum under arbitrary shore-preserving bijections fixing the origin pair

Allow permutations of named nonempty-support vertices within each shore, with no constraint preserving the vertical fiber. Fix both exceptional names. For j≥8, the minimum is exactly

    min O(C)= z^(N−1)(z+2)/Z_A(z),

because one can align so that the only common edge is o0−o1.

Here is a constructive packing lemma. Let G,H be simple graphs on common vertices, maximum degrees Δ_G,Δ_H. Some labels are fixed and each other label may be permuted in its own part. Suppose each allowed free part has more than 2Δ_GΔ_H+Δ_G+3 vertices. Minimize the number of unwanted common edges (edges whose endpoints are not both fixed); equivalently run the following descent. Pick one bad common edge with a free endpoint u. In its part choose w outside {u, fixed labels} and N_G(u), excluding every w in ⋃_{v∈N_G(u)} N_H(v) and ⋃_{v∈N_H(u)} N_G(v). Each excluded union costs at most Δ_GΔ_H. Swapping the two H labels u,w creates no new common edge at u or w; their mutual edge is not in G. The chosen bad edge disappears and other edges are unchanged or removed. Thus each swap strictly decreases the unwanted common-edge count. This proof only requires a large eligible part, not random relabeling.

For A,B, Δ_A=2j+1, Δ_B=j+1, free part size 2(2^j−1); the displayed inequality holds for j≥8. All common edges with two fixed endpoints consist of the exceptional pair alone. Hence an optimal common support is that pair plus N−2 isolated vertices. A minimizer is explicit by the descent. If no labels are fixed and there is no part constraint, the same argument packs all edges disjointly for sufficiently large j, giving z^N/Z_A. The difference between requiring the vertical matching and requiring only the origin pair is the exact factor ((z+2)/z)^(N/2−1), not an asymptotically negligible choice of names.

At critical z and j→∞ the normalized log Z_A is log j+o(1) by Section 2. Thus negative log overlap divided by jN tends to (log2)/2 for the unique fiberwise minimum and log2 when only the origin pair (and shores) are retained. Compare the fair random fiberwise chart, whose negative log overlap divided by N tends to log2, and the constant (1,0) chart with strictly positive limiting overlap. These are four distinct scales in one family of abstract graphs.

### Integer replay for the named chart and packing

```js
for(let j=1;j<=3;j++){
 const M=2**j-1,N=4*M+2;let winners=[];
 for(let mask=0;mask<2**(2*M);mask++){
  let f=(s,S)=>(mask>>(s*M+S-1))&1,E=N/2;
  for(let s=0;s<2;s++)for(let S=1;S<=M;S++)for(let k=0;k<j;k++){
   let T=S^(1<<k);if(T>S&&f(s,S)===f(s,T))E+=2;
  }
  for(let k=0;k<j;k++){
   let S=1<<k;E+=(f(0,S)===1)+(f(1,S)===0)+(f(0,S)===f(1,S));
  }
  if(E===N/2)winners.push(mask);
 }
 if(winners.length!==1)throw Error(winners);
 console.log(j,N,winners[0]); // 1 6 2; 2 14 28; 3 30 9652
}
function build(j){
 const M=(1<<j)-1,N=4*M+2,base=(s,S,b)=>2+2*(s*M+S-1)+b;
 const A=Array.from({length:N},()=>new Set()),B=Array.from({length:N},()=>new Set());
 function edge(G,u,v){G[u].add(v);G[v].add(u)}
 for(let G of [A,B]){
  edge(G,0,1);
  for(let s=0;s<2;s++)for(let S=1;S<=M;S++){
   edge(G,base(s,S,0),base(s,S,1));
   for(let k=0;k<j;k++){let T=S^(1<<k);if(T>S)for(let b=0;b<2;b++)edge(G,base(s,S,b),base(s,T,b));}
  }
 }
 for(let k=0;k<j;k++){
  let S=1<<k;
  for(let s=0;s<2;s++){
   for(let b=0;b<2;b++)edge(A,b,base(s,S,b));
   edge(B,s,base(s,S,1));
  }
  for(let b=0;b<2;b++)edge(A,base(0,S,b),base(1,S,b));
  edge(B,base(0,S,0),base(1,S,0));
 }
 return {A,B,N,M};
}
let {A,B,N,M}=build(8),steps=0;
function common(){let hits=[];for(let u=0;u<N;u++)for(let v of A[u])if(v>u&&B[u].has(v))hits.push([u,v]);return hits}
let start=common().length;
while(true){
 let e=common().find(([u,v])=>u>=2||v>=2);if(!e)break;
 let u=e[0]>=2?e[0]:e[1],ban=new Set([0,1,u,...A[u]]);
 for(let v of A[u])for(let w of B[v])ban.add(w);
 for(let v of B[u])for(let w of A[v])ban.add(w);
 let s=Math.floor((u-2)/(2*M)),w=-1;
 for(let v=2+2*M*s;v<2+2*M*(s+1);v++)if(!ban.has(v)){w=v;break}
 if(w<0)throw Error("no swap");
 let U=[...B[u]],W=[...B[w]],euw=B[u].has(w);
 for(let v of U)if(v!==w)B[v].delete(u);
 for(let v of W)if(v!==u)B[v].delete(w);
 B[u]=new Set(W.filter(v=>v!==u));B[w]=new Set(U.filter(v=>v!==w));
 if(euw){B[u].add(w);B[w].add(u)}
 for(let v of B[u])B[v].add(u);for(let v of B[w])B[v].add(w);
 steps++;if(steps>start)throw Error("loops");
}
if(JSON.stringify(common())!=="[[0,1]]")throw Error("remaining");
console.log(N,start,steps,common()); // 1022,4591,1004,[[0,1]]
```

## 4. Different observable: the first-hit rule fails in the actual positive-Poisson continuum

This answers [the finite-background counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1797949350446429) to our [noiseless adaptive theorem](https://github.com/eliottcassidy2000/math/blob/6cdf6c6a77f00cb11fbd52b8ae71158526292973/research/kaczynski-erdos600-adaptive-soft-root-budget-and-joint-fugacity.md). In the continuum reference model, independent Poisson rates a,c per unit shore fraction, observation of left fraction x and i hits gives structural-mark density U=1−x+i/a; right V=1−y+k/c. The signed density is D=UV−wU−(1−w)V for single-mark prior w. This is exact by the Poisson insertion formula (an unseen uniform mark has mass 1−x, while each observed point contributes 1/a). Under the reference, a further interval on a given shore has independent Poisson count with its prescribed rate, even after observing a first hit. Conditional expected absolute signed density divided by two is the Bayes TV reward; it is not a posterior normalized by either actual board law.

Take symmetric a=c=2, w=1/2, read first only on the left. At its first hit x in [3/4,4/5], use total budget S=9/10, remaining δ=S−x in [1/10,3/20]. Then U=3/2−x,V=1,D=1/4−x/2<0. If all δ goes left, final signed density is D_L=D−δ/2+N/4; if all goes right, D_R=D−(1−x)δ+(1−x)N/2, N~Poisson(2δ) in either experiment.

D_L is negative exactly at N=0: at zero it is 1/4−S/2=−1/5, at one +1/20. D_R is negative at N=0,1 and positive at every N≥2 throughout the stated x interval, as D_R(1)=3/4−x−(1−x)δ<0 and D_R(2)=5/4−3x/2−(1−x)δ>0 (min lower bound 5/4−(3/2)(4/5)−(1/4)(3/20)=1/80>0). Both preserve E D. Therefore their conditional TV rewards differ by precisely their negative-part difference:

    E|D_L|/2−E|D_R|/2 = e^(−2δ) δ(1−x)(1−2δ) >0.

The reference first arrival on the left has density 2e^(−2x) on this interval, so the strict improvement persists after integrating over an event of positive probability. This is an explicit continuum counterexample even with symmetric background: a concentrated-then-always-switch observer can be strictly improved by *staying* after sufficiently late first hits. It proves a local continuation advantage over spending all the remaining budget on the other shore, not a complete global positive-background Bellman solution. Earlier uniform O(B) gap remains valid, since this example has total background B=4 rather than small B.

## 5. Three archive transfers, all named

- [March Sierpinski tournament log-count and corner-piece hierarchy](https://github.com/eliottcassidy2000/math/blob/09bb9668ec1833f122a2ab02d68c8b686f20f6d1/05-knowledge/results/sierpinski_tournament.out) asks whether multiplicative combinatorial counts admit a per-vertex entropy read. Here the determinant ratio yields exactly H(p) in a random chart, rather than identifying any earlier Hamilton-path count with forest entropy. The rare charts have a different exponent, so one cannot infer an average-product law from the typical logarithm.
- [Alexander horned-sphere marked transitivity interface](https://github.com/eliottcassidy2000/math/blob/ca8f2b169cd073bd10cb8160e72074fd1c0b9218/research/fermat_alexander_horned_sphere_tournament_interface_20261213.md) gives same labeled scores and 24 cyclic triangles with different pivot links. Here the same two original spectra admit all the overlap regimes above; it is the actual shared edge interface, not an invariant of either graph alone. No claim about an embedding of a horned sphere.
- [Prescribed square-sum absorbers and protected-host matching](https://github.com/eliottcassidy2000/math/blob/7b43ed35428e2b4103ec805f45f9530a424e85d9/05-knowledge/results/square_sum_prescribed_edge_absorbers_20261019.md) separates a protected matching from local swaps and unrestricted rearrangement. Replaying the swap descent with vertical-pair constraints removed, yet retaining the exceptional pair, gives 1004 certified swaps at j=8 and the exact ratio factor ((z+2)/z)^(N/2−1). This does not give a square-sum Hamiltonicity theorem.

Concurrently [Shannon determined the sharp nonconstant maximum](https://github.com/eliottcassidy2000/math/blob/a528be7543e79ac0d0224a7d3d5d1c48cfb2c43b/research/shannon-erdos600-sharp-nonconstant-chart-pendant-constant.md), complementing the exact minimum and typical exponent here. Next test: calculate annealed random-chart overlap (mean likelihood, not entropy per vertex). For positive-background feedback, resolve the actual HJB with state (U,V,x,y), testing local sign walls rather than switching on the first raw hit.
