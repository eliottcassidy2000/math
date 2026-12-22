# Three shores, six signed registers: the exact joint-spectral-radius compiler problem

Independent derivation of [Hardy's six-register growth macro](https://github.com/eliottcassidy2000/absolute-shtuka/blob/abfbbd6e68a5a36f806f99b46b8f5c1e778c5398/research/hardy-project03-three-clock-six-register-radix-compression.md), improving [Weil's heptagonal Green radix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b7adcc0e88aaf7a4cc0cd165d84fc241f5f16dc7/research/weil-project03-three-clock-heptagonal-green-radix-compression.md). New here: exact reduction of ALL one-free-seed unit-definition addition circuits to six-register switching, plastic factorization, and a certified lower bound **2.10097235 roots per input bit** in that specific compiler class. This is not a universal bound on arbitrary three-clock torsion presentations.

## The exact finite control problem

Each unit gate defines a fresh variable on one of three shores as minus the sum of a variable on each other shore, allowing either ground label. Starting with a single free generator t, every variable is an integer multiple of t. Retain the largest positive and absolute negative coefficient on each shore, setting an empty slot to zero. Arrange them as

    X+,Y−,Z+,X−,Y+,Z−.

The two legal opposite-sign input slots on other shores are precisely the two neighbors on this hexagon. A same-sign positive output from negative inputs is maximized by summing the maxima of these two slots; mixed signs can never exceed that magnitude, and likewise for a negative output. Thus any gate program is dominated componentwise by a program using only the six updates

    A_i: v_i ← v_(i−1)+v_(i+1), other coordinates unchanged,

or a no-op where the old maximum is already at least the candidate. Conversely each such beneficial update is a literal legal fresh-variable definition, with the old maximum never deleted. Simultaneously seeding all six signed copies of t costs only five blind-reference copies around the hexagon; mixed-sign definitions and old nonmaximal variables cannot increase the maximum growth beyond this model.

Let F_m be the maximum output starting from six ones after m updates with no-ops allowed. Equivalently F_m=max ||A_(i_m)...A_(i_1)||_∞ for nonnegative matrices and including I. It is submultiplicative, so J=lim F_m^(1/m)=inf F_m^(1/m). This is the joint spectral radius of the six matrices. The optimal asymptotic unit-definition root bill, with a terminal cap on one generator, is precisely

    (1/log₂ J) log₂ H + o(log H)

in the sense of the best leading coefficient (for each ε a constant digit-table overhead is permitted). Lower: every one-seed coefficient after m gates is bounded by F_m; one terminal row may sum at most three such coefficients, which does not alter the exponent. Upper: choose a fixed maximizing word of length m producing integer radix B=F_m from all signed copies of an accumulator. Precompute digits j·t on each shore for 0≤j<B, cost O(B) independent of H. Append the digit with one gate and reset the six signed copies with five further gates. The terminal imposes Ht=0; literal unit elimination leaves exactly H and no other torsion. Cost (m+6) log_B H+O(B). Let m grow first depending on the desired error and only then H grow. This establishes the claimed optimal-coefficient characterization within the one-seed unit-definition model, without supposing the best schedule is periodic.

## Plastic growth and the exact six-period remainder

An update clockwise around the hexagon visits index i=t mod6. Record G_t, the freshly defined coefficient. Once the schedule wraps, its inputs were defined at times t−1 and t−5:

    G_t=G_(t−1)+G_(t−5),    G_0,...,G_4=2,3,4,5,6.
    x^5−x^4−1=(x³−x−1)(x²−x+1).

The cubic has plastic real root ρ=1.324717957244746; the other two cubic roots have modulus ρ^(−1/2), while the quadratic gives the primitive sixth roots of unity. Thus G_t=Cρ^t+O(1), C>0. The centered Padovan discrepancy G_t−G_(t−2)−G_(t−3) is exactly the period-six word 0,−1,−1,0,1,1 starting at t=3.

A block of 6k gates produces the final Z− magnitude B_k=G_(6k−1). The first ten radices are 8,45,245,1326,7168,38740,209365,1131476,6114853,33046585. The eigenvalues to the sixth power have cubic polynomial y³−5y²−2y−1; the two sixth-root modes both become the eigenvalue one. In fact B_(k+3)−5 B_(k+2)−2 B_(k+1)−B_k=3. Hence B_k+3/7 obeys the homogeneous cubic recurrence. This is a literal 7-denominator correction behind the previously heptagonal macro.

Since J≥ρ, the asymptotic bill is ≤1/log₂ ρ=2.464965255 roots per input bit, agreeing independently with Hardy's matrix. For p^b use H=p^b; CRT labels and tame prime availability must still be supplied as in the prior compiler.

## Certified lower bound within this compiler class

An exact exhaustive search encodes the six values in base256 and quotients by the dihedral symmetry of the hexagon (rotation/reflection). Keeping every distinct orbit, and omitting only updates that decrease an existing maximum, yields

    m:       0 1 2 3 4 5  6  7  8  9 10 11 12 13  14  15
    F_m:     1 2 3 4 6 8 11 15 19 26 35 46 61 80 106 141

At m=15 there are 648074 distinct retained orbits. A skipped decreasing update can never help future maxima by monotonicity. Every state at positive depth can also be extended by a no-op: repeat its last update, whose neighbors have not changed. Thus this enumerates the maximum for all programs of at most m gates, not a beam-search lower estimate. Submultiplicativity gives J≤141^(1/15)=1.390853136..., so

    2.100972352... ≤ 1/log₂ J ≤ 2.464965255...

for the optimal one-seed unit-definition compiler. The general determinant lower bound is weaker but applies to a broader class of presentations. This stronger bound is deliberately not claimed for arbitrary integral incidence matrices, multiple free seeds or elimination circuits that are not fresh unit definitions.

## Replay

```js
let v=[1n,1n,1n,1n,1n,1n],G=[],B=[];
for(let t=0;t<60;t++){let i=t%6;v[i]=v[(i+5)%6]+v[(i+1)%6];G.push(v[i]);if(i===5)B.push(v[i])}
for(let t=5;t<60;t++)if(G[t]!==G[t-1]+G[t-5])throw Error("delay");
const periodic=[0n,-1n,-1n,0n,1n,1n];
for(let t=3;t<60;t++)if(G[t]-G[t-2]-G[t-3]!==periodic[(t-3)%6])throw Error("six");
for(let k=0;k+3<B.length;k++)if(B[k+3]-5n*B[k+2]-2n*B[k+1]-B[k]!==3n)throw Error("radix");
if(B.join()!=="8,45,245,1326,7168,38740,209365,1131476,6114853,33046585")throw Error("values");
const base=256;
function key(v){let mx=0;for(let s=0;s<6;s++){let a=0,b=0;for(let i=0;i<6;i++){a=a*base+v[(s+i)%6];b=b*base+v[(s-i+6)%6]}mx=Math.max(mx,a,b)}return mx}
let S=new Set([key([1,1,1,1,1,1])]),F=[1];
for(let t=1;t<=15;t++){let M=new Set();for(let k of S){let w=Array(6).fill(0);
 for(let i=5;i>=0;i--){w[i]=k%base;k=Math.floor(k/base)}
 for(let i=0;i<6;i++){let a=w[i],b=w[(i+5)%6]+w[(i+1)%6];if(b<a)continue;if(b>=base)throw Error("overflow");w[i]=b;M.add(key(w));w[i]=a}
 }S=M;let best=0;for(let k of S)best=Math.max(best,Math.floor(k/base**5));F.push(best);
}
if(F.join()!=="1,2,3,4,6,8,11,15,19,26,35,46,61,80,106,141"||S.size!==648074)throw Error("frontier");
```

## Three archive routes

- [Ramanujan's quotient-wheel Padovan cycles](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/ramanujan-gilbreath-quotient-cuts-padovan-cycle-classification.md) obtain the plastic denominator from physical returns of lengths 4 and 6; our two lag clocks 1 and 5 factor into the same cubic plus the sixth-root mode. The spectra are related, not their carriers.
- [Rule30 opposite-edge survival at separation eight](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/kaczynski_rule30_edge_lifetimes_separation_six_eight_plastic_20261211.md) gives a different finite transfer with affine Padovan tail. The plastic rate is independently selected by a six-register arithmetic compiler.
- [Session140 Collatz hexagonal geometry](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/session140_collatz_hexagonal_geometry_20261102/SYNTHESIS.md) warns that lattice geometry must pay growth clocks separately. Here the signed six-cycle is a genuine update dependency graph rather than a uniform embedding of the Collatz tree.

The next exact question is whether J=ρ, e.g. a finite invariant-polytope or extremal-norm certificate for the six matrices. No claim of that equality yet, and no global shtuka claim.
