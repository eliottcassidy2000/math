# Recovering the missing Collatz child from the odd-direction census

Let $F$ be any binary prefix-tree isometry at width $h+1$. Write $A,B$ for the two width-$h$ maps on suffixes obtained by fixing the low input bit. With $N=2^h$, define the derivative matrix
$$
 B_U(d,s)=N^{-1}\#\{x: U(x)\oplus U(x\oplus d)=s\},\qquad
 E(U)=\|B_U\|_{\mathrm F}^2 .
$$
This is the number of surviving ordered four-corner triples divided by $N^2$. Let $O(F)$ denote the contribution of **all odd** directions to $E(F)$, including both endpoint orientations. The odd stratum is among the standard measurements in the native census. [Search and normalizations](RANDOM-TREE.md)

**PROVED.** Put $D_A=B_A,D_B=B_B$. Then
$$
\begin{aligned}
 O(F)&=\langle D_A,D_B\rangle_{\mathrm F},\\
 E(F)&=E(A)+E(B)-\tfrac34\|D_A-D_B\|_{\mathrm F}^2,\\
 E(B)&=4E(F)-6O(F)-E(A),\qquad
 \|D_A-D_B\|_{\mathrm F}^2=4(E(F)-2O(F)).
\end{aligned}
$$
Thus an odd-direction census recovers the exact energy of an unmeasured sibling if the other child's energy is known. In particular the odd stratum is at most half the total, with equality precisely when the two derivative histograms coincide.

For even input directions the parity bit cancels, giving the table $(D_A+D_B)/2$. For odd directions, after swapping the two endpoints if necessary, their suffix outputs have the table $C(d,s)=\Pr_x[A(x)\oplus B(x\oplus d)=s]$. Squaring and summing removes the output label and imposes
$$
          A(x)\oplus A(y)=B(x\oplus d)\oplus B(y\oplus d).
$$
Set $e=x\oplus y$ and $z=x\oplus d$. The free variables $x,z$ range independently for each $e$. This turns $\|C\|_{\mathrm F}^2$ into $\langle D_A,D_B\rangle$ with exactly the required normalization. Adding the even and odd contributions proves all identities.

**A tree-wide sum of squares.** Follow a uniformly random raw input prefix down the two child maps, writing $F_\sigma$ for the remaining suffix map. The conditional four-corner survival probability $E(F_\sigma)/2^{h+1-|\sigma|}$ is a submartingale up to the fixed terminal depth. Its conditional drift at a node with children of size $N$ equals $3\|D_A-D_B\|_{\mathrm F}^2/(8N)$. Summing at every node gives
$$
 2^{h+1}-E(F)=\tfrac34\sum_{|\sigma|<h+1}
     \|B_{F_{\sigma0}}-B_{F_{\sigma1}}\|_{\mathrm F}^2 .
$$
In particular the entire deficit from preserving every losing plane is distributed over actual sibling discrepancies, with nonnegative summands and no independent branch model. Equality is equivalent to $F$ being affine for XOR: all triples survive exactly when the triple $(x,y,0)$ forces the affine identity. At one node the criterion concerns only the two histogram matrices.

For ordinary Collatz, $Q(2x)=2Q(x)$ and $Q(2x+1)=1+2Q(3x+2)$. The sibling recovered from the native census is precisely $Q(3x+2)$. The width-22 native row and its odd stratum give
$$
 E_{21}(Q(3x+2))=270051044477/4294967296=62.8761585049\ldots,
$$
while $E_{21}(Q)=66.293924\ldots$. The squared sibling discrepancy is $5426231420531/68719476736=78.9620596410\ldots$. These are exact consequences of already counted native tuples rather than a new extrapolation. If limits $E_h(Q)/h\to a$, $O_h(Q)/h\to b$ exist, the companion section necessarily has slope $3a-6b$ and the squared discrepancy has slope $4a-8b$. [Native counts and held-out tests](RANDOM-TREE.md)

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/sibling_energy.py` for an independent direct check on every prefix-tree permutation through three bits and on both native child branches.

## The unmeasured width-22 companion

**FINITE-EXACT.** Substituting the full width-23 native count and its odd stratum into the proved sibling identities gives
$$
 E_{22}(Q(3x+2))=\frac{1136035760215}{17179869184}\approx66.1259843162,\qquad
 \|D_A-D_B\|_{\rm F}^2=\frac{22896420680291}{274877906944}\approx83.2966931932 .
$$
The two inputs measured on the 23-bit parent were $E_{23}=80926257070499/1099511627776$ and $O_{23}=906716193597/34359738368$, and its other child was the measured width-22 native map. [Full valuation census and independent replays](RANDOM-TREE.md#the-complete-native-23-bit-holdout)
