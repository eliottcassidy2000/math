# Exactly how much Nim information a Collatz parity code erases

A concurrent result measured information loss for reversible tensor updates by the dimension of the image of the old observation kernel. Apply that test to a different reversible update, the permutation of addresses by an acceleration itinerary. Here a single four-coin position witnesses the **first** lost bit and its dyadic translates witness **every** further bit. [Concurrent kernel criterion](../shannon_nim_cyclic_update_information_loss_spectrum_20261211.md) · [Which guarded fractions preserve planes](FOUR-COINS.md)

Fix $h\ge1$. A population is one bit $b_x$ at each of $2^h$ addresses. Its readings are the parity of the number of coins and the XOR of their addresses:
$$
 L(b)=\bigoplus_{x:\,b_x=1}(1,x)\ \in\mathbb F_2\oplus\mathbb F_2^h .
$$
The update moves each occupied address $x$ to $Q_h(x)$, where $Q_h$ is the parity itinerary of $T(2x)=x,\ T(2x+1)=a x+c$, with $a$ odd. Denote this permutation of populations by $U_h$. Let $\ell$ be the greatest depth at which $Q$ acts linearly, allowing $\ell=\infty$; the congruences in the four-coin theorem determine $\ell$ exactly. On the first $\min(\ell,h)$ bits the old XOR determines the new XOR.

**PROVED.** The complete uncertainty space given the old reading is
$$
 L U_h(\ker L)=\{0\}\oplus\{v\in\mathbb F_2^h:v\equiv0\bmod 2^{\min(\ell,h)}\}.
$$
On a uniformly random population, for every old reading in the image, the new XOR is uniform on the indicated translate. Exactly $\max(0,h-\ell)$ additional independent binary observations are necessary and sufficient for exact decoding. For the usual $3x+1$ map $\ell=2$: precisely the bottom two bits of the old game determine the corresponding new values, and all $h-2$ upper bits can be lost. The hidden subspace here is for the uniform *whole* population space. On a single four-coin position the game has the more specific losing-set test in the companion note.

Indeed, lower-bit linearity gives the containment. If $h>\ell$, the nonlinearity of $Q_{\ell+1}$ provides a plane $P=\{0,x,y,x\oplus y\}$ whose coded XOR is nonzero. That XOR has least nonzero bit $\ell$. Use these same four representatives at every higher precision. For $0\le j<h-\ell$ the dilated plane $2^jP$ remains within the board and has zero old reading. Since $Q_h(2^j x)=2^j Q_{h-j}(x)$, its new XOR has least nonzero bit $\ell+j$. The $h-\ell$ triangular witnesses are independent and span the asserted space. Conditioning a uniform population on its old readings gives a uniform affine space; linearity of the update on *population bits* proves the distribution claim. Distinguishing $2^{h-\ell}$ possibilities costs that many choices, or $h-\ell$ binary reports, and a basis for the high output bits attains the cost. If $h\le\ell$ there is no hidden bit.

For classical Collatz use the same seed $P=\{0,1,2,3\}$ at every precision. The dilations of this one seed realize a basis even though their supports meet at address 0. Addition of the old and new readings is symmetric difference of occupied cells. It follows that *every* possible hidden change can be realized as a union modulo two of explicitly selected, individually losing four-coin positions. Gaussian elimination in ascending bit order chooses these positions one at a time.

The argument applies to any compatible family of permutations of binary words fixing zero for which deleting a low zero commutes with the recoding. The proof needs the full addresses to synthesize the physical perturbations. The uncertainty dimension alone cannot determine the fraction of single four-coin planes that survive.
