# Joint local-drop and original-height repayment clock on physical Collatz rails

**PROVED distributional theorem** for a growing family of actual positive odd cores, not individual-orbit independence or Collatz convergence. This gives the joint law requested by the [physical first-height CLT](https://github.com/eliottcassidy2000/each-problem/commit/40c153bf081b78c78fbee34fbe68ea7c918a2fb0), and complements the [finite spill parity certificate](https://github.com/eliottcassidy2000/math/commit/a2c5b97e262cefd856cfb48092c538026adecaaa).

Write n=4·8^ℓ a−5 with a odd positive, spill x=4·9^ℓ a−5 after the ℓ literal 110 blocks, and sample uniformly among odd a≤Y_ℓ. Let τ be the first subsequent shortcut time strictly below n. Start a fresh local-height mark after the three deterministic initial odd steps at the spill; reset at each first strict fall below the current mark. Let K be the number of completed such local drops by τ. Set
```
A=log₂(9/8), B=log₂3, γ=1−B/2.
c=A/γ≈0.8188416793.
```
Assume (log₂Y_ℓ−cℓ)/sqrt(ℓ)→+∞, exactly the finite-source budget of the cited physical CLT.

Use iid fair bits ξ only to define a *finite word comparison law*. Let D_j=∑_{i≤j}(1−Bξ_i); ζ=min{j≥1:D_j>0}, and U=D_ζ. Then 0<U≤1, ζ has exponential tail, and m=Eζ, h=EU=γm by Wald's identity. Define a covariance matrix
```
Σ=(A/h) Cov( −(U−h)/h, ζ−(m/h)U ).
```
The pair of actual positive-integer clocks satisfies the joint CLT:
```
((K−Aℓ/h)/sqrt(ℓ), (τ−cℓ)/sqrt(ℓ)) ==> Normal₂(0,Σ).
```
Numerical replay of exact ballot cutoffs gives m≈3.49265185219, h≈0.72479074529, A/h≈0.23444698011, and
```
Σ ≈ [[0.04372654871, 0.37584628645],
      [0.37584628645, 11.94162002292]].
```
The correlation is approximately 0.520123. The original-height time variance agrees with the prior CLT. The new first coordinate counts successive *physical local-height drops*, whose total number fluctuates jointly with repayment time.

## 1. All local marks are physical before the available bit horizon

Choose a horizon J=cℓ+o(ℓ) with (J−cℓ)/sqrt(ℓ)→∞ and log₂Y_ℓ−J→∞, possible by the hypothesis. The source a=2k+1 maps to x=8·9^ℓ k+4·9^ℓ−5 with odd multiplier after its factor 8, so every residue lift of 7 mod8 occurs once per period 2^(J−3). The first three shortcut bits are 111; the next bits have TV from the uniform prefix at most 2^(J−3)/floor((Y_ℓ+1)/2)=o(1). No continuation beyond that finite register is used.

Every intermediate shortcut state within J is ≥x/2^J. For *any* segment of length j≤J starting at z, with s odd bits, the elementary affine bound from the cited proof is
```
3^s z ≤ 2^j T^j(z) ≤ 3^s(z+2^j).
```
If 3^s≥2^j there is no strict drop. If 3^s<2^j, their difference is an integer ≥1, so a strict drop follows whenever z>2^(2j). Uniformly this holds: z≥x/2^J>2^(2J) for all large ℓ because 3J<ℓ log₂9−O(1) (3c≈2.4565<log₂9≈3.1699). Thus every local first-drop block, starting at any reset within the window, agrees *exactly* between coefficient and integer arithmetic. This simultaneous subblock statement is stronger than a bound on one endpoint.

Restart after the three fixed odd bits. The original height wall is at Aℓ+3(B−1)+o(1) in the logarithmic deficit coordinate; the actual affine logarithmic error up to J is uniformly exponentially small, as shown by the same cited proof. With deterministic ε_ℓ→0, the original physical crossing time is squeezed between the coefficient first passages above Aℓ+3(B−1)−ε_ℓ and Aℓ+3(B−1)+ε_ℓ. Being the first actual crossing below n, that time is also a local strict record (every earlier value was ≥n). Hence the ladder count is the number of consecutive physical local records reached by this time.

## 2. Renewal-reward and stable threshold squeeze

Under fair words the strict descending-factor ladder blocks are iid pairs (ζ_i,U_i), distributed as (ζ,U); each starts at a stopping index of the independent bit sequence. The first dip tail is a ballot probability, bounded by exp(−I j) using the positive drift of D_j, with I=(1/B)ln(2/B)+(1−1/B)ln(2(1−1/B))>0. Thus all the required second moments exist and Wald gives h=γm.

For a threshold b tending to infinity, define
```
K_b=inf{r:U₁+...+Uᵣ>b}, T_b=ζ₁+...+ζ_(K_b).
```
This is exactly the coefficient first passage above b: any first crossing is a new strict positive record. The overshoot in the sum U is bounded by 1. By renewal LLN K_b/(b/h)→1. Put j_b=floor(b/h). Kolmogorov's maximal inequality on centered iid pairs and this LLN show that their sums at K_b and at j_b differ by o_p(sqrt b): first restrict |K_b−j_b|≤δ b, bound the maximum centered partial sum on either δb neighborhood, and let δ→0. The equation for the threshold then linearizes to
```
K_b−b/h = −Σ_{i≤j_b}(U_i−h)/h + o_p(sqrt b),
T_b−mb/h = Σ_{i≤j_b}(ζ_i−(m/h)U_i) + o_p(sqrt b).
```
The iid multivariate CLT at j_b, with b=Aℓ+O(1), gives exactly Σ.

The actual threshold is squeezed between two such values separated by 2ε_ℓ. After the first crossing of the lower value, future ladder increments are fresh in the comparison word model. Because U>0, fix δ>0 with P(U≥δ)>0; for all large ℓ the interval width is smaller than δ. If the upper crossing is not already reached, the wait for a ladder increment ≥δ is geometric, and the sum of its finitely many ζ's is tight (finite mean even accounting for their dependence on U). Consequently the two ladder counts and times differ by O_p(1), so either threshold, and the actual physical time and record count in the window, have the same CLT. The horizon J exceeds the compared mean crossing by ω(sqrtℓ), so truncation at J discards probability o(1). Transfer back through the exact finite-prefix TV bound completes the proof.

The last-step deficit identity also gives the prior odd-count fluctuation: the number O of odd steps through τ satisfies B O=τ−Aℓ+O(1). Thus its Gaussian fluctuation is the second coordinate above divided by B, not an independent third dimension.

## 3. Numerical covariance replay

At j, a surviving word with a odd bits has D_j≤0 iff a≥ceil(j/B). A newly failed word contributes mass 2^(−j) and U=j−Ba. The following DP uses exact integer cutoff verification, double arithmetic to sum the probabilities. Geometric tail bounds control length moments; since U≤1, mixed moments have at most the same polynomial-in-j tail as ζ². Printed decimals are numerical values, not exact symbolic constants.

```js
const B=Math.log2(3),A=Math.log2(9/8),gamma=1-B/2;
let v=new Float64Array(1002);v[0]=1;
let m=0,m2=0,y=0,y2=0,ty=0;
for(let j=1;j<=1000;j++){
 let next=new Float64Array(1002),cut=Math.ceil(j/B);
 if(3n**BigInt(cut)<2n**BigInt(j)||3n**BigInt(cut-1)>=2n**BigInt(j))throw Error("cut");
 for(let a=0;a<=j-1;a++)if(v[a]){
  let pr=v[a]/2;
  for(let z of [a,a+1])if(z<cut){
    let R=j-B*z;m+=j*pr;m2+=j*j*pr;y+=R*pr;y2+=R*R*pr;ty+=j*R*pr
  }else next[z]+=pr;
 }
 v=next;
}
let vy=y2-y*y,vt=m2-m*m,cv=ty-m*y,k=A/y;
console.log({m,h:y,rate:k,c:A/gamma,
 s11:k*vy/(y*y),s12:k*(-cv/y+m*vy/y**2),
 s22:k*(vt+(m/y)**2*vy-2*m/y*cv)});
```
The scalar variance s22 also agrees with A B²/(4γ³) from the cited direct first-passage CLT, a check on the renewal-reward calculation.

## Archive links and remaining boundary

[October atomic return/source ledger](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md) keeps local and original-source measures separate; [Pell-marked first-drop clock](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/research/collatz-pell-growing-rung-gaussian-first-drop.md) supplies the original Gaussian constants, not the new renewal reward. The present proof controls both clocks on the identical named source prefix, and never supplies fresh bits after it is exhausted. No fixed-core or orbitwise descent conclusion follows.
