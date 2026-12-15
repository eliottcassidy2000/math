# Level five: the modular Euler character acts on the tournament converse split

This supplies an actual finite map behind [the level-five modular comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/level-five-four-kinds-of-cutoff.md), not an identification of all the numerical peaks. It also sharpens the [archived converse audit](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/two_edge_transport_20261102/ARITHMETIC_AND_SOURCE_AUDIT.md): the unlabelled self-converse fraction is strictly decreasing from size five onward.

## The exact bridge, in the ordinary five-letter action

Let G = A5, the level-five quotient of PSL2(Z). Choose s=(12)(34), t=(135), of orders 2 and 3, with st of order 5. They generate G (the generated order is divisible by 30; A5 has no index-two subgroup). Use the connected bipartite coset graph X: edges g∈G, and endpoints g⟨s⟩ and g⟨t⟩. This is the quotient of the C2*C3 Bass–Serre tree by the level-five kernel. Its 30+20 vertices and 60 edges give χ=−10, also (−1/12)·120 from the SL2 formulation with central stabilizer included. Write the Euler character E=Q[V(X)]−Q[E(X)], a virtual G-representation. On the identity, a double transposition, a three-cycle, and either class of five-cycles its values are respectively −10,2,2,0. Indeed only the respective stabilizer can fix cosets; the centralizer sizes for the order-two and order-three elements are 4 and 3, and both nonidentity elements of ⟨t⟩ are conjugate in G.

Now let W be the permutation space on the 2^10 labeled tournaments on five letters and let R reverse every arc. It commutes with G. The two fixed-board columns are
```
element type         multiplicity     Tr(g|W)    Tr(gR|W)   E(g)
identity                   1           1024        0        −10
double transposition      15              0       64          2
three-cycle               20             16        0          2
five-cycles               24              4        0          0
```
For a double transposition R leaves six free pair-orbit bits; ordinary invariance under an involution is impossible because a transposed pair would have both orientations. Odd-order g cannot reverse a tournament since iterating until the odd order is reached would leave R. For the plain fixed-board counts use respectively 10,4,2 free edge-orbit bits. Averaging over the **same** G gives dimension 24 and reversal trace 16 on W^G. No odd-order automorphism of a tournament is odd as a vertex permutation, so each S5 isomorphism class splits into two G-orbits. These two copies have the same reversal behavior at five since an anti-involution is even here. This recovers 12 ordinary classes, eight fixed classes and two converse pairs.

More substantially, set Z=(W⊗E)^G. Its graded dimensions can be read using graph homology since finite-group invariants are exact over Q. The table gives
```
superdimension Z = (−10·1024+20·2·16)/60 = −160
supertrace of R = (15·2·64)/60 = 32.
```
Therefore the two reversal eigenspaces have superdimensions −64 and −96. Concretely, on (W⊗H_0(X))^G they have dimensions 20,4; on (W⊗H_1(X))^G they have dimensions 84,100. The same 15 order-two rotations appearing in the modular lift are precisely the signed Burnside support. The trace does not need any analogy to identify them: it uses the same permutations acting on the same five names.

## Exact monotonicity after the peak among orders with nontrivial converse pairs

Write A_n for all unlabelled classes and S_n for the self-converse ones, n=2m+e with e=0 or 1, E_n=binom(n,2). The reference terms are A_n^0=2^E_n/n! and S_n^0=2^(m²+em)/(2^m m!).

Signed Burnside is the trace of R on the relabeling-invariants of the board space. An ordinary fixing permutation can have only odd cycles, since tournament automorphism groups have odd order. Its number of free edge orbits is Σ(ℓ_i−1)/2+Σ_(i<j)gcd(ℓ_i,ℓ_j). A reversing permutation can have only lengths 2 mod 4, with at most one fixed vertex: an odd cycle longer than one gives the contradiction on adjacent vertices, while an antipodal pair on a cycle of length divisible by four would flip under an even power. These allowed cycles suffice, since every unordered-edge orbit that swaps endpoints has odd half-length, and all others have even length. For the even-cycle lengths 2a_i, where a_i are odd and sum to m, the free-bit count is m+2Σ gcd(a_i,a_j)+e·#parts.

There are elementary tail estimates. In ordinary Burnside, a term moving k vertices loses at least 2k(n−k)/3 cross-edge bits plus 2 binom(k,2)/3 internal bits: each nontrivial orbit has length at least three and no edge touching a moved vertex is fixed. There are at most n^k such permutations. Therefore the ratio of aggregate nonidentity mass to the identity term is bounded by Σ_(k≥3) q^k with q=n·2^(-(n−1)/3), provided q<1.

In the signed sum let s be the total a-mass in parts at least three and t their number, so t≤s/3. Against the all-ones term, bit loss across singletons and these parts is 2(m−s)(s−t); among these parts the loss is at least s(s−t) by 2gcd(a,b)≤a+b. The fixed-point contribution cannot reduce loss. The centralizer ratio is at most (2m)^s, and there are at most 2^s partitions of s. Hence the signed nonleading mass is bounded relative to S_n^0 by Σ_(s≥3) p^s with p=4m·2^(-2m/3). In particular both full sums lie between their reference term and twice that term for n≥20, and are asymptotic to the reference terms with relative error O(n³2^(−n)). The error exponent follows by cubing q and p; changes from rounding m only alter the constant.

The ratio of the reference proportions between even order 2m and the next odd order is (2m+1)/2^m; between odd order 2m+1 and the next even it is 2^(−m). Multiplying either by four still gives less than 1 for n≥20. The short exact replay below proves the remaining adjacent comparisons, n=5 through 19. The global fraction is 1 at n≤3, so the “maximum at five” statement is true only once there are nontrivial converse pairs (starting at n=4). Equivalently S_n/((A_n−S_n)/2) peaks at five on that domain, with value 4. The principal logarithmic cost is quadratic in n, unlike the ball-volume tail.

## The volume, polycube, MRB and logical controls

As written, π^(n/2)/(n−2)! has adjacent ratio √π/(n−1) for n≥2 and peaks at n=3. The archived dimension-five formula is the unit-ball volume V_n=π^(n/2)/Γ(n/2+1), not the first expression. Here V_(n+2)/V_n=2π/(n+2), making five the odd maximum and six the even maximum; V_6/V_5=5π/16<1. This is a genuine but different peak mechanism.

There is a third factorial dictionary in [Kurz's polycube hull work, II.1 and II.5](https://arxiv.org/html/2612.18485v1): convexification of a union of equal cubes commutes with adding the cube to their centers. For a coordinate star with nonnegative arm lengths L_i, the center hull is the simplex with vertices 0,L_i e_i. When added to [0,1]^d, divide its hull into regions indexed by coordinates larger than one; the excesses in those coordinates form that projected simplex. The result is Σ_S ∏_(i∈S)L_i/|S|!. This factorial counts simplex projection coordinates, not Gaussian dimensions or tournament rearrangements. Its fixed-sum extremum comes from balancing lengths, since replacing two lengths by more equal values holds their sum fixed and increases their product in every elementary symmetric term jointly.

The MRB series is Σ_(n≥1)(−1)^n (exp(log(n)/n)−1). On the negative reversal eigenspace of Z, R^n has supertrace −96(−1)^n. Hence this series is also the normalized alternating supertrace of exp(log(n)/n)−1 on that fixed space. This gives an exact parity realization, not a closed form: the scalar kernel is still prescribed independently. In the number-theoretic calculation η(s)=(1−2^(1−s))ζ(s), so at s=−1 alternation changes −1/12 to +1/4; the first MRB expansion layer instead reads η′(1)=γ log 2−(log 2)²/2. Keeping both the operator and the kernel avoids treating all three as the same invariant. See the [archived first-moment and Bernoulli work](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/heraclitus_mrb_local_bernoulli_spectral_inversion_20261210.md) and [Burns's MRB manuscript](https://www.academia.edu/172013743/The_MRB_Constant_Rationale_Structure_Computation_and_Arithmetic).

The [Ackerman–Freer–Knight Lean theorem](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L18-L40) is a useful type check: it gives both decidability and countable finite-arity type spaces while asserting an ℵ₁ countable-model spectrum, with no perfect family of pairwise nonisomorphic models. Finite marked profile counts do not specify a classification of global objects. In our setting the character calculation takes actual finite G-orbits and their incidences as input; it does not imply a countable-tournament or absolute-shtuka analogue.

## Small exact replay
```js
function parts(n,min=1){if(!n)return [[]];let r=[];for(let i=min;i<=n;i+=2)for(const p of parts(n-i,i))r.push([i,...p]);return r}
function fact(n){let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p}
function z(p){let c={};let z=1n;for(const k of p){c[k]=(c[k]||0)+1;z*=BigInt(k*c[k]);}return z}
function gcd(a,b){return b?gcd(b,a%b):a}
function count(n){let F=fact(n),A=0n,S=0n;for(const p of parts(n)){let e=p.reduce((s,j)=>s+(j-1)/2,0);for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)e+=gcd(p[i],p[j]);A+=(F/z(p))*(1n<<BigInt(e))}
for(const p of parts(n>>1)){const lengths=p.map(i=>2*i);let e=(n>>1)+(n%2)*p.length;for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)e+=2*gcd(p[i],p[j]);S+=(F/z(lengths))*(1n<<BigInt(e))}if(A%F||S%F)throw Error(n);return[A/F,S/F]}
for(let n=5;n<20;n++){
 const [a,s]=count(n),[b,t]=count(n+1);
 if(s*b<=t*a)throw Error(n);
}
```
