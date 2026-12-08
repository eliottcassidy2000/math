# The marked fourth slot: escape, an invisible distinction, or a carry

The useful correspondence is not “all fours are the same.” It is: keep a reference or interface, classify the other readings relative to it, and identify what happens to the distinguished state when the next piece is attached. The fourth state can be a true escape, a valid state whose label was forgotten, a forbidden overlap, or a state which needs one more digit.

## 1. The real critical quartet is uniquely quadratic

For the monic unicritical family f_c(x)=x^d+c, define b_d=(d−1)d^(−d/(d−1)). The real bounded-critical-orbit parameter set is
  * [−2^(1/(d−1)), b_d] for even d;
  * [−b_d,b_d] for odd d.
For even d and c≤b_d let β be the larger nonnegative fixed point. The interval [−β,β] is invariant exactly when c≥−β, equivalent to β≤2^(1/(d−1)). When c is below that threshold, f_c(c)=c^d+c>β, and from there the orbit increases and escapes. When c>b_d, f_c(x)>x for x≥0 and the critical orbit increases without a fixed point. For odd d and c≥0, monotone iteration from 0 converges exactly when a nonnegative fixed point exists, equivalent to c≤b_d; negation gives the other half. Thus within the fixed integer quartet −2,−1,0,1 the bounded/escape counts shrink 3/1 (d=2) → 2/2 (even d≥4) or 1/3 (odd d≥3). This makes the old quartet (preperiodic repeller, period-two center, period-one center, escape) a sharp characterization of d=2 in this family. A reflected odd-degree family cannot have the same asymmetry.

## 2. One exact quotient, three old readings

An apex has three Boolean contact signs. Quotient by simultaneous sign reversal, giving Q=F₂³/⟨111⟩. The zero (uniform pair of words) is distinguished; cycling the three coordinates cycles the three nonzero classes. The same projection on the punctured cube is exactly the Fano pencil through 111: remove the vector 000, and the fiber over zero is the single point 111, while the three remaining fibers are the three pairs on the three lines through it. Put back the missing vector, and the pencil is the complete two-sheet quotient. This is a literal identification of maps, not just matching sizes. It gives 7 points or 21 point–line flags; neither is automatically a forbidden Hamiltonian count.

P¹(F₃) is another presentation: t↦t+1 cycles its three finite points and fixes ∞. There is a C₃-equivariant bijection to Q, with ∞↔0 and a choice of starting phase. But it does not preserve all the signs: the projective double transposition t↦−1/t lifts to J²=−I, and another lift V=[[1,1],[1,−1]] mod3 has V²=−I and JV=−VJ. Hence the three nontrivial rotations by 180° in the projective Klein group lift to Q₈; no equivalent split lift will keep the same returns. This matches the earlier four-vertex signed-return/bar-transport distinction.

## 3. Exact 3+1 theorem for tournaments of unbounded order

Let T have three nonempty ports indexed 0,1,2 and an automorphism cycling those ports. Attach a single apex that beats all of each selected port, and loses to all vertices of each remaining port. Write x_i=1 if the apex beats port i. Let W_ij count ordered decompositions of V(T) into two nonempty directed paths, with the first ending in port i and the second beginning in port j. For starts/ends at the apex, the coefficient at x_i in the difference is S_i−E_i, where S_i/E_i count H(T) paths starting/ending in i. Both are H(T)/3 by symmetry. Internal placements therefore give exactly
  H(x)=H(T)+Σ W_ij(1−x_i)x_j.
The array W is circulant. The two uniform profiles give H(T); all six mixed profiles have gain Δ=W_01+W_02, since every nontrivial cut of the three ports adds one of each off-diagonal type. In particular the uniform profile cannot have a *larger* total. If there are paths of the prescribed types the gain is strictly positive, and by Rédei it is even. In a cyclic blow-up C₃[B] with nonempty equal modules B it is positive: concatenate one Hamiltonian path in each B, and split the resulting three-run path at either interport step.

Equivalent second-moment statement: with signs y_i=2x_i−1,
  H=H(T)+(Δ/4)(3−y₀y₁−y₁y₂−y₂y₀).
Every nontrivial Fourier coefficient on Q is −Δ/4. Uniform averaging over the four classes gives mean H(T)+3Δ/4 and variance 3Δ²/16. There is no cubic term because deletion of one apex breaks a Hamiltonian path at most once into two paths. But a single Fourier value already recovers the count difference under the rotation hypothesis. This is different from computing all arbitrary tournament counts from quadratic probes.

For T the 1st, 2nd, or 3rd lex power of C₃, the pointed tournament sizes 4, 10, 28 give the following uniform→mixed totals:
  4: 3→5;
  10: 3159→13635;
  28: 417382500592116023859→5043418765845480931023.
Note distinctness from the ten-vertex transitive backward-seam count 257. The exact conservation rule here comes from three **rotated ports** and ordered path covers, not from the size alone. This also gives 3·3 recurrence structure at the 27-core, without equating it to the integer 27 in Collatz.

To replay, on a single module B compute g_r=count of partitions into r ordered nonempty directed paths via subset convolution with H(B[S]). In a Hamilton path of C₃[B], a maximal run in a port is a directed path in that module, and consecutive runs have cyclically successive ports. For each such run word multiply ∏g_(number of visits to port i), sum. For W_ij use two run words with the prescribed terminal and initial ports, and add visits before multiplying. No enumeration of all paths on 27 vertices required.

```js
function verify() {
function masks(k){const n=3**k, R=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(i==j)continue;let p=3**(k-1);while(Math.floor(i/p)%3==Math.floor(j/p)%3)p/=3;let a=Math.floor(i/p)%3,b=Math.floor(j/p)%3;if((b-a+3)%3==1) R[i]|=1<<j;}return R}
function part(R){let n=R.length,F=1<<n,dp=Array.from({length:F},()=>Array(n).fill(0n)),g=Array(F).fill(0n);for(let i=0;i<n;i++)dp[1<<i][i]=1n;
for(let m=1;m<F;m++)for(let i=0;i<n;i++)if(dp[m][i]){g[m]+=dp[m][i];for(let j=0;j<n;j++)if(((R[i]&~m)>>j)&1)dp[m|1<<j][j]+=dp[m][i];}
const G=Array.from({length:n+1},()=>Array(F).fill(0n));G[0][0]=1n;for(let k=1;k<=n;k++)for(let m=1;m<F;m++)for(let z=m;z;z=(z-1)&m)G[k][m]+=g[z]*G[k-1][m^z];return G.map(x=>x[F-1]);}
function calc(k){const R=masks(k),g=part(R),n=R.length;const word=(s,l)=>{let v=[0,0,0];for(let i=0;i<l;i++)v[(s+i)%3]++;return v;};
const product=(x,y=[0,0,0])=>x.reduce((a,b,i)=>a*(g[b+y[i]]??0n),1n);
let H=0n, W=[0n,0n,0n]; for(let l=1;l<=3*n;l++) for(let s=0;s<3;s++)H+=product(word(s,l));
for(let a=1;a<3*n;a++)for(let b=1;b<=3*n-a;b++)for(let j=0;j<3;j++)W[j]+=product(word((3-(a-1)%3)%3,a),word(j,b));
return {n, g:g.map(String),H:String(H),W:W.map(String), gain:String(W[1]+W[2]), mixed:String(H+W[1]+W[2])}}
return [0,1,2].map(calc)
}
console.log(verify());
```

## 4. Same atom, different gluings: Ferrers and Collatz

For Zeckendorf, let the four relative charts be adjacent marks 00,01,10,11. Choose the uniform class to represent 11 and the three mixed classes to represent the other three using an affine labeling of Q. In the apex formula subtract H(T) and divide by Δ to read precisely the valid-chart indicator. Compose **by sharing the marked bit**, not by multiplying the number three. The transfer matrix is M=[[1,1],[1,0]], with (1,1)M^(n−1)(1,1)^T=F_(n+2) for n≥1. Its characteristic roots φ and −φ^−1 are the fixed points of z²−1. They are the negatives of the golden two-cycle values of z²−2 (previous note). M² has determinant 1 and trace 3; M⁴ trace 7. The recursion is therefore a marked gluing of three allowed states, and the fourth is a forbidden overlap. This is a composition of boundary tables, not a single tournament realizing every Fibonacci integer by this recipe.

For Collatz, the odd input classes x mod 8 give v₂(3x+1)=1,1,2,≥3 in some order; the unique deep-carry class is x≡5. Under the minus rule it is x≡3. Reflection x↦−x conjugates the valuations and swaps the two exceptional classes. On lifting to the next dyadic precision there is exactly one continuation of the deep branch; every other branch has already resolved its valuation. More generally −1/3 and +1/3 in Z₂ are the singleton limits of these nested exceptional classes, not integer escape points. This is a fourth state meaning “ask for the next digit.” Odd CRT addresses cannot select it. The quartet thus does not assert that every Collatz trajectory eventually retreats.

## 5. Other retained distinctions

* Berggren: after the root, three outward choices plus the one known parent. Its fourth port is an incoming history, not an inadmissible child. Keeping signed Euclid vectors restores 27 depth-three addresses that collapse to 18 under the mod-3/mod-5 projective view.
* Moore and square-sum: at an old vertex a used incoming edge excludes that edge from nonbacktracking exits, but that local rule does not certify global Hamiltonian completion. The square-sum 12-board has three components of sizes 3,4,5; the attachment through 15 can close a circuit, while the branch attached by 18 can create a third leaf. Thus a seemingly equivalent fourth choice can fail by global path feasibility. The local C₃ port theorem above is genuinely global because W counts completed path covers.
* Golay and signed quarter-turn: the one bit left after erasing an octad and knowing its outside is a kernel, not a rejected word. Signed holonomy in the J/−J example is another version of why the lift has to survive to the next attachment.
* Three meanings to keep distinct: a true escape changes whether boundedness is possible, a forbidden overlap contributes zero, and a hidden phase or carry can be resolved only by enriching the interface. The exact tournament/Fano/Ferrers transport operates on the last two; it does not identify orbits across these theories.

Sources: [unicritical connectedness loci](https://annals.math.princeton.edu/2009/170-2/p08); [Babai–Cameron on tournament switching](https://doi.org/10.37236/1516); [Grinberg–Stanley on tournament path parity](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf).
Earlier files: [Mandelbrot quartet](mandelbrot_quartet_catalan_berggren_petersen_20261208.md), [elliptic and Ferrers carry](elliptic_19_37_ternary_ferrers_20261208.md), [projective flags](reciprocity_projective_flags_chanpak_20261208.md), [ten-vertex seam](ten_vertex_quartet_seam_recursion_20261208.md), [metagraph and square-sum attachment](metagraph_line_ports_square_sum_moore_trade_20261208.md).
