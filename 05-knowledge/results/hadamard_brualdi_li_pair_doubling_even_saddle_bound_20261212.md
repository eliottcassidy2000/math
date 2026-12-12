# The sharp even Perron penalty comes from the signed tournament double

Euler's even-quotient saddle bound can use the exact Perron extremizer. [Drury's theorem](https://www.sciencedirect.com/science/article/pii/S0024379511007749) identifies the Brualdi–Li tournament as the maximum-Perron-root even tournament. The extra connection is that Brualdi–Li is precisely the [signed double of a transitive tournament](./hadamard_tournament_inverse_signed_uniform_pair_doubles_20261212.md), up to the common choice of inside signs. This gives a short resolvent equation and the exact even loss from the uniform trial in the Hamiltonian saddle.

Let r=2n be even ≥4, ρ=ρ_BL the maximal adjacency Perron root, and put T=2ρ+1 and Δ=(r−1)/2−ρ, so T=r−2Δ. Write B for the n×n transitive skew sign matrix. In the orthonormal pair coordinates the doubled skew matrix is [[0,−I],[I,2B]], and the all-ones vector becomes (√2·1,0). At a Perron root, the adjacency relation 2A=J−I+S gives 1ᵀ(TI−S)^(-1)1=1. Eliminating the plus and minus coordinates yields
```
Δ = 1ᵀ ((T²+1)I−2TB)^(-1) 1.
```
More generally changing the pair signs to ε replaces the two vectors 1 in this last quadratic form by ε; the skew polynomial stayed the same but the plain-ones probe changes.

For the transitive B and a=(T²+1)/(2T), solve (aI−B)x=1. Consecutive x coordinates have ratio (a−1)/(a+1), by subtracting adjacent equations. Summing this geometric progression and using the first row gives
```
1ᵀ(aI−B)^(-1)1 = (1−((a−1)/(a+1))^n)/(1+((a−1)/(a+1))^n).
```
Consequently
```
Δ = tanh(r·atanh(1/T))/(2T),           T = r−2Δ.
```
This elementary equation computes the sharp even Perron penalty. In particular with c=tanh(1) and s=1−c²,
```
Δ = c/(2r) + [c²+s(c+1/3)]/(2r³) + O(r^(-5)).
```
For the expansion note that T∈[r−1,r] by the score bounds, then the equation gives T=r+O(1/r), and substitution of the Taylor series improves the remainder as displayed.

## Equal-size Hamiltonian saddle consequence

In the positive saddle for transitive-class blow-ups of any strongly connected even quotient, test the common value z=log(1+1/ρ_BL). It lies on or inside the admissible surface by Drury's result and thus bounds the growth rate with equal class sizes. Relative to the hypothetical regular same-order benchmark z_reg=log(1+2/(r−1)), the penalty per blown-up vertex in the exponent is at least
```
log(z/z_reg) = (tanh 1)/r² + O(r^(-3)).
```
This improves the constant from the crude norm estimate. It is sharp as a Perron/uniform-trial bound, is valid for the actual saddle as a bound, and **does not assert that the Brualdi–Li quotient maximizes the fully optimized saddle**. The independent per-class weights may penalize even its quotient beyond the uniform trial. Nor does this interchange the growing number of classes with an asymptotic coefficient theorem for fixed r.

Reference for the explicit block convention: [Burk and Tsatsomeros, On the Brualdi–Li matrix and its Perron eigenspace](https://www.emis.de/ft/34715). The use of the physical skew inverse gives a direct bridge between the two sign choices and the scalar penalty.
