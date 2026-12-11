# Cyclic tetrahedral factor joins: parity obstruction, paired reads, and invisible correlations

**PROVED** for the explicitly marked ring below, with generically separating weights where stated. **FINITE-EXACT** checks at the end. No assertion about unrestricted integer sum–product.

This is the next case after [Ramanujan's join-tree factor decoder](ramanujan_triangle_tetrahedron_factor_join_carry_20261211.md). It also uses the single-gluing versus mixture distinction from [the mixture-sector work](https://github.com/eliottcassidy2000/math/commit/f412905e9869a4d3c60db08e0720c419c41fb4ec), and the [triangle/four-channel cut](lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md) principle of testing higher pattern reads on one fixed fiber. Here it is the physical ring, not an assumption of disjoint components, that splits the observable. Concurrent [Heraclitus](heraclitus_cyclic_factor_join_parity_optimal_quadratic_reads_20261211.md) independently obtained the even edge-glued count and the two pure-gluing quadratic budgets, extends them to arbitrary equal halves, and treats one unrestricted erasure. The new results here are the mixed vertex/edge palette count and the exact mixture filtration and correlation kernel.

## Ring carrier and exact counts

Take variables x_i indexed modulo L≥3. The r factor occurrences at x_i form a simplex E_i. Introduce disjoint, marked sets S_i of size s_i≥1 shared by E_i and E_(i+1). E_i consists of S_(i−1), S_i, and r−s_(i−1)−s_i private occurrences; assume these sizes are nonnegative. There are no other overlaps, and no factor occurs in three simplices. Factors are distinct, normalized linear polynomials with nonzero coefficients at exactly their specified variables. As in the join-tree case, fixing the product recovers the factors by unique factorization, and giving them row colors so that each E_i is rainbow is equivalent to an ordered row decomposition. The global color action is free; divide by r! for unordered tuples.

Choose the color set C_i on S_i. Its size is s_i, and consecutive palettes must be disjoint. For each closed palette walk there are exactly

    ∏_i s_i! (r−s_(i−1)−s_i)!

labeled fillings. The palette walk count itself is the trace of the product of rectangular 0–1 disjointness matrices between successive subset levels. In particular:

* Triangles joined only at vertices give (2^L+2(−1)^L)/6 unordered decompositions.
* Tetrahedra joined only at vertices give 2^L(3^L+3(−1)^L)/24.
* Tetrahedra joined only along disjoint edges give **no decomposition for odd L** and **2^(L−2)** for even L. Consecutive palettes are forced complements. The odd ring is therefore a real obstruction, although every consecutive pair and every open subchain has a rainbow coloring.

For mixed tetrahedral joins with every s_i=1 or 2, and at least one 1, use z for the number of arcs from a singleton separator to its next singleton with no intervening pairs, and p for the number with a nonempty string of pair separators. The palette walk count is exactly

    3^z 6^p + 3(−1)^L 2^p.

To see this, let B be the 4×6 incidence of disjoint singlets and pairs and P the complement permutation on pairs. An empty string contributes J−I. A string of k≥1 pairs contributes BP^(k−1)Bᵀ, equal to 2I+J for k odd, or 2(J−I) for k even, by the direct incidence count. These matrices share the constant line and its 3-dimensional complement. Their eigenvalues on the line are 3 and 6, and on the complement −1 or 2(−1)^(k−1). The product of contrast signs is (−1)^L. This supplies the mixed formula after the same factorial multiplier. The trace recipe works also for legal triples among the separators and for other r.

## Even edge-glued tetrahedra: sharp quadratic budgets

Write L=2k. The two alternating palettes are disjoint two-color sets. Within each parity, choosing the first orientation as a gauge leaves k−1 relative swap bits. Thus a row decomposition is a pair of independent phases in G=(Z/2)^(k−1). Each of the four row polynomials uses only separators of **one** parity, one factor per separator. The two parity sectors arise from the ring and were not imposed by a row label.

For generic incidence weights, the adjacent quadratic [x_i x_(i+1)] compares the orientations at S_(i−1) and S_(i+1) and uniquely reads their relative swap. The factors on S_i contribute no such term because a linear factor cannot produce a quadratic with itself. Each adjacent read gives at most one bit. The comparison graph consists of two k-cycles (parallel edges at k=2). Keeping a spanning path in each recovers the phases, so the exact adjacent-probe budget is 2k−2, even adaptively. Keeping all 2k reads tolerates one arbitrary erasure, but not one arbitrary wrong answer: changing one swap changes two incident probe answers.

If arbitrary raw degree-two coefficients are allowed, the sharp cost **halves to k−1**. Compare x_0 with x_(2j), j=1,…,k−1. In the even sector these variables lie on S_0 and S_(2j); in the odd sector on S_(−1) and S_(2j−1). In each sector its piece of the coefficient is one of the two paired dot products. All four sums are generically distinct: the two changes in dot product are products of coefficient differences with disjoint formal weight variables, so none of the possible collisions is an identity. Any degree-two coefficient takes at most four values (one same/different bit per sector; zero if it tests the same linear factor within a sector). Degree-one reads are constant. The lower bound follows from the 4^(k−1)-element fiber and the four-way outcome bound, also for adaptive probes. These are raw coefficients, not arbitrary grouped measurements.

## Mixtures: full sum sees both marginals but never their correlation

Let F(a,b) be the sum of the four row polynomials for phases a,b∈G. Since each row uses only one palette sector,

    F(a,b) = A(a) + B(b).

Therefore every mixture of row sums depends only on the two phase marginals, at *every* coefficient degree and for *all* weights. For example, equal mixtures on the main and opposite diagonals of a 2×2 choice rectangle agree in the full sum and have the same fixed product on every underlying gluing. The statement concerns a mixture of sums on a fixed product fiber, not a product taken after mixing rows.

Here are the exact surviving dimensions. For generic weights, the affine dimension seen through degree d is

    2 Σ_{2≤j≤min(d,k), j even} C(k,j).

In particular the total affine dimension is 2(2^(k−1)−1). If m=2^(k−1), the invisible subspace on signed mixture differences of mass zero has dimension (m−1)², exactly the zero-marginal directions.

Proof: describe a phase by k signs modulo simultaneous sign reversal. In a fixed sector a raw coefficient of degree d can use at most d separators, so it sees only their characters; these must have even support. For the reverse inclusion use a specialization: on factors at S_i set both coefficients of x_(i+1) to zero, and the two coefficients of x_i to 1 and 2. This sits on the boundary of the full-support parameter space and is used only to witness a nonzero rank minor. In this specialization each parity owns its variables outright. For a nonempty subset I of one parity, the squarefree coefficient of ∏_(i∈I)x_i equals

    ∏_(i∈I)(3/2 + z_i/2) + ∏_(i∈I)(3/2 − z_i/2),

where z_i is the sector sign. It has only even characters supported in I, and includes the I-character with nonzero coefficient whenever |I| is even. Induction in |I| yields every even character through degree d, independently in both sectors. The rank lower bound transfers to generic full-support weights by polynomial minors. Positive rational weights are available by perturbing the specialization, and rescaling each variable clears denominators without changing any rank or separation result.

A six-tetrahedron ring is already a useful test: 16 pure gluings, just 2 suitably chosen raw quadratic reads to identify one gluing, but full mixtures have 6 visible and 9 invisible affine directions. The next carrier to try is a ring with one extra separator that touches both palettes: does it couple the phases, or only change the count by an independent local factor?

## Two sharp boundaries from the parallel discussion

**Positive weights at most 3 suffice for the full four-way quadratic bank.** Give each factor pair on an even separator the two weights (1,2), in a fixed order at both endpoints. On odd separators give them (1,3). In a nonlocal quadratic that compares two different separators in each sector, changing the match in the even sector changes its piece by magnitude 1, while changing the odd match changes it by magnitude 4. Thus the four possible sums are distinct. This uses exactly the same palette across all queries, including the erasure cycle on x-even variables (parallel comparisons at k=2). The cap 3 is optimal for a coefficient required to distinguish all four outcomes: weights from {1,2} give each nonzero product of differences magnitude 1, so the sum of two two-valued pieces takes at most three values. This is a two-pair read specific to the even ring, distinct from [Riemann's full-permutation small palettes](riemann_simplex_join_optimal_small_integer_palettes_20261211.md).

**Sharp support for a degree cutoff in one sector.** Fix the other sector, or ask whether a nonzero difference of one marginal by itself can be invisible. Pin one reference sign to +1. An even character on k signs of size at most d becomes exactly the set of all characters of degrees at most t=2⌊d/2⌋ on k−1 free signs: an odd support among the free signs is completed with the pinned sign. Consequently, for t<k−1 and generic weights, an invisible signed trade requires at least 2^t positive and 2^t negative marginal atoms. Each bound is sharp. The elementary induction starts at t=0, where total mass zero forces at least one of each sign. For t≥1 pick any coordinate varying in the support. Both slices are nonzero and kill all characters through degree t−1, as follows by multiplying those characters by a single-coordinate indicator. Summing the two inductive bounds proves the claim. The alternating trade on a (t+1)-dimensional coordinate cube achieves equality. When t≥k−1 there is no nonzero such marginal trade. If instead both marginals vanish, the earlier 2-by-2 rectangle trade still gives invisibility at *all* degrees, with precisely two atoms of each sign; fewer cannot work, since one atom fixes both its marginals uniquely.

## Replay

Run with Node. The checks cover all 1,016 mixed 1/2 separator patterns at lengths 3–9, both decoding banks on 1,364 phase pairs through k=6, and 10,664 Fourier-support checks at the explicit specialization. The finite checks support but do not replace the proofs.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const fact=n=>n<2?1:n*fact(n-1);
function direct(r,s){let total=0; const L=s.length, M=1<<r;
 function f(i,p,initial){if(i===L){if(!(p&initial))total++;return;}
 for(let x=1;x<M;x++)if(pc(x)===s[i]&&!(x&p))f(i+1,x,i?initial:x);
 } f(0,0,0);return total;
}
function tetra12(s){
 const t=s.filter(x=>x===1).length,L=s.length;
 if(!t)return L%2?0:6;
 let z=0,p=0;
 for(let i=0;i<L;i++)if(s[i]===1){if(s[(i+1)%L]===1)z++;else p++;}
 return 3**z*6**p+3*(-1)**L*2**p;
}
let rings=0,families=0,values=0;
for(let L=3;L<=9;L++)for(let m=0;m<1<<L;m++){
 const s=Array.from({length:L},(_,i)=>1+(m>>i&1));
 if(direct(4,s)!==tetra12(s))throw Error("mixed ring");
 const label=s.reduce((p,q,i)=>p*fact(q)*fact(4-q-s[(i+1)%L]),1);
 if((tetra12(s)*label)%24)throw Error("row quotient");
 rings++;
}
for(let k=2;k<=6;k++){
 const L=2*k,n=1<<(k-1),N=n*n;
 const phase=Array.from({length:N},(_,i)=>[2*(i%n),2*Math.floor(i/n)]);
 function evalParity(S,z){let a=1,b=1;
 for(let j=0;j<k;j++)if(S>>j&1){let q=z>>j&1;a*=1+q;b*=2-q;}
 return a+b;
 }
 for(let parity=0;parity<2;parity++)for(let S=1;S<1<<k;S++){
  for(let K=0;K<1<<k;K++){
   const d=pc(K);
   const fourier=phase.reduce((a,z)=>a+(-1)**pc(z[parity]&K)*evalParity(S,z[parity]),0);
   // Fixing the first sign identifies K with K xor 1; use the unique even representative.
   const J=d%2?K^1:K;
   if((fourier!==0)!==((J&S)===J))throw Error("Fourier support");
   values++;
  }
 }
 const seen=new Set(),double=new Set();
 for(const z of phase){
  const sig=[];
  for(let parity=0;parity<2;parity++)for(let i=0;i<k-1;i++)sig.push(((z[parity]>>i)^(z[parity]>>(i+1)))&1);
  seen.add(sig.join("")); double.add(Array.from({length:k-1},(_,i)=>((z[0]>>(i+1))&1)+2*((z[1]>>(i+1))&1)).join(""));
 }
 if(seen.size!==N||double.size!==N)throw Error("phase decoder");
 families+=N;
}
console.log({rings,families,values});
```
