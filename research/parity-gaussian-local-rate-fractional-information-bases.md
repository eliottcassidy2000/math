# Local code rate can also certify the Gaussian bound

[Hadamard's local obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e61f0626312eca6122cbe1d35189c19d3e588c9c/research/parity-gaussian-local-coding-rate-obstruction-and-type-compression.md) shows that the maximum local rate can defeat the independent Gaussian bound even when the global average rate is small. There is a sufficient condition in the same named statistic, independent of rank and minimum distance as separate parameters.

Let C⊂F₂^n be the dependency code of fair sign characters and C_S its shortening to a set S of actual rows. Put rho=max_(S nonempty) dim(C_S)/|S|. Then **rho≤10/49** guarantees the independent Gaussian bound for all weights and frozen signs. More generally rho≤1/tau suffices whenever log(1+z^tau)/tau≤D(z) for all 0≤z<1. This uses fractional information bases. In contrast, rho=1/4 already fails for the [eight-row rank-two example](https://github.com/eliottcassidy2000/math/blob/878730a38b820becbf61c1affd0c940d2e0ee527/research/random-chowla-rank-two-overlap-six-is-sharp.md): its rank-two support is all eight rows, and its three rank-one supports have lengths five, five, and six. Thus the critical universal local rate lies between 10/49 and 1/4, with the latter endpoint not safe. This is an abstract random-sign bound, not deterministic Chowla.

## Basis capacity equals maximal local rate

A set B of generator columns is an information basis when its projection identifies every word of C. Write r=dim C. Every basis must use at least dim(C_S)=r−rank(S^c) columns of S. Conversely there is a probability distribution on information bases with inclusion probability at most rho at every named row. Here is a direct finite proof.

If the convex hull of basis indicators misses the closed downwards orthant x_i≤rho, a separating weight w with w_i≥0 certifies that every basis has cost >rho Σ_i w_i. (Nonnegative weights are forced since the orthant is unbounded downwards.) But the increasing-weight greedy basis has maximal rank on every initial weight segment. For every threshold t it therefore uses exactly r−rank({i:w_i≤t})=dim(C_{ {i:w_i>t} }) high-weight columns. This is at most rho times the number of high-weight columns. Integrate in t to contradict the separating certificate. Thus the supremum over actual shortenings is exactly the minimal uniform marginal cap for a distribution of information bases.

## Fractional Hölder pays Gaussian slack

Put z_i=|tanh(t w_i)|, and let probability weights mu_B be the information-basis distribution. Assume tau rho≤1. For each codeword c,

    prod_i z_i^c_i ≤ prod_B [prod_(i in B) z_i^(tau c_i)]^mu_B,

since the exponent on coordinate i on the right is at most c_i. The case of zero sites follows by a limit. Apply weighted Hölder to the sum over c; because projection onto B is bijective, the result is

    log Σ_(c in C) prod_i z_i^c_i
      ≤ Σ_B mu_B Σ_(i in B) log(1+z_i^tau)
      ≤ (1/tau) Σ_i log(1+z_i^tau).

The positive Fourier expansion upper-bounds the true exponential moment after multiplying this sum by the product of coshes. The stated scalar inequality pays for the correction from the existing Gaussian slack. No regularity or equalization assumption on weights is required. Using a nonuniform marginal cap gives the stronger marked bound with the actual inclusion probability in place of 1/tau in the first sum.

## Rational scalar certificate at tau=49/10

Put z=u^10. Expand the positive series for D(z), through j=14 in z^(2j). Divide both sides by u^40 for u>0. Use log(1+x)≤x−x²/2+x³/3 with x=u^49. The polynomial to be proved nonnegative is the truncation of D/u^40 plus (5/49)u^58 minus (10/49)u^9 and (10/147)u^107. On 2,048 equal intervals lower-bound its positive terms at the left endpoint and upper-bound its two negative magnitudes at the right. All tests are strict; u=0 follows by continuity. The implicit threshold from this scalar test is a little better (numerically tau≈4.8523), but is not needed for the rational statement.

```js
const Q=2048n,J=14;
const odd=Array.from({length:J-1},(_,i)=>BigInt(3+2*i)),prod=odd.reduce((a,b)=>a*b,1n);
const den=294n*prod*Array.from({length:J},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
let h=0n;const A=[];
for(let j=2;j<=J;j++){h+=prod/BigInt(2*j-1);A.push([h*(den/(prod*BigInt(2*j))),20*(j-2)]);}
A.push([5n*den/49n,58]);
const N=[[10n*den/49n,9],[10n*den/147n,107]],max=20*(J-2);
for(let i=0n;i<Q;i++){
 const P=A.reduce((s,[k,j])=>s+k*i**BigInt(j)*Q**BigInt(max-j),0n);
 const U=N.reduce((s,[k,j])=>s+k*(i+1n)**BigInt(j)*Q**BigInt(max-j),0n);
 if(P<=U)throw Error(String(i));
}
console.log(Number(Q));
```

## Archive bridges

- [Adaptive graphic rank in the Kakeya/runner needles](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/07-reflections/kakeya-needles-are-an-adaptive-graphic-rank-not-a-dimension-analogy-codex-S16.md) evaluates rank on a physically named local subset. Here an exact greedy identity on each named upper weight segment is what proves fractional feasibility.
- [Marked Gauss shells](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/named_shell_hall_pairing_gauss_20261208.md) distinguish a whole-cycle matching from a cut with names retained. Likewise a global average basis size cannot certify all the cut capacities, but the shortening profile can.
- [Two-state torsion lattice](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/two_state_binary_torsion_lattice_20261130/README.md) explicitly separates a binary stencil and its integral behavior. The basis certificate acts on the binary dependency space only, not the true arithmetic signs.
