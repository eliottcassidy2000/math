# Returning-lattice divisibility lowers the stationary-wedge depth again

For the stationary dyadic wedge of size $2^L$ near $z=-1$, the old finite Smith exponents and the returning exponents $a+g_i$ stabilize for all
\[
 a=v_2(z+1)\ \ge\ 3\lfloor L/2\rfloor+1 .
\]
This lowers [the projected-pencil threshold](./ramanujan_stationary_wedge_projected_pencil_halves_stable_depth_20261212.md) of $2L$ for odd $L$ or $2L+2$ for even $L$. It is a sufficient, not claimed sharp, bound. This does not certify any unresolved finite/raw wedge index.

Use the notation $C(z)=(I-5X)(\sum_{j=0}^L2^j z^jD_j)/2$. Let $F$ be the rational sum of the returning character depths, those of parity opposite to $L$, and $E$ the complementary depths. Write $T=C'(-1)P_F$ for the derivative projected to $F$. The new point is
\[
 T(F\cap\mathbb Z_2^{2^L}) \ \subseteq\
 2^\gamma\mathbb Z_2^{2^L},\qquad \gamma=\lfloor L/2\rfloor+1 .
\]

## Equal sibling sums on the return lattice

For an integral $f\in F$, when depth $j+1$ is absent we have $D_{j+1}f=(D_j f)/2$: the two child residue sums agree. At an arbitrary level $j$ the residue sums are divisible by $2^b$, where $b$ is the number of absent depths in $j+1,\ldots,L$. This follows by descending from the leaf sums: adding two divisible sums retains their common divisor, and adding two equal sums gains a factor of two. Here $b=\lceil(L-j)/2\rceil$ because depth $L$ is absent.

In the derivative, pair each returning index $j$ with its following, absent index $j+1$. On $F$ their weights combine into $(-1)^j 2^{j-1}D_j f$ by the equal sibling identity; at $j=0$ interpret the formula as $D_0f/2$, which is precisely the contribution from index 1. The outside factor is $I-5X$.

* If $L$ is odd, the paired indices are $j=0,2,4,\ldots,L-1$. For $j\ge2$ the exponent $j-1+\lceil(L-j)/2\rceil$ is at least $\gamma$. For $j=0$ the constant vector $D_0f$ is multiplied by $-4$, giving exponent at least $\lceil L/2\rceil+1$ after the division by 2.
* If $L$ is even the paired indices are $j=1,3,\ldots,L-1$. At $j=1$ the vector $D_1 f$ has only depth 1 (the constant depth is absent), so $I-5X$ multiplies it by $6$, gaining one on top of its $L/2$ powers of 2. For $j\ge3$ the exponent $j-1+\lceil(L-j)/2\rceil$ is already at least $\gamma$.

## Feed the whole-block divisibility into the pencil

In the integral Smith coordinates of $C(-1)$, the pencil from the projected-pencil proof is
\[
 C(-1)+tT=\begin{pmatrix}D+tA J&tA\\tB J&tB\end{pmatrix},
 \qquad t=z+1 .
\]
Here $D$ is the nonsingular old pivot block, $J$ is the projection of the old domain basis to the saturated return lattice (entries of valuation at least $-L$), and $A,B$ are the two blocks of $T$ acting on the saturated return domain. Both $A$ and $B$ are divisible by $2^\gamma$ by the preceding calculation. Let $h$ be the maximum exponent of $D$, equal to $L-1$ for odd $L$ and $L+1$ for even $L$ by [Hardy's singular spectrum](./hardy_dyadic_wedge_stationary_minus_one_smith_specialization_20261211.md).

If $a-L+\gamma-h\ge1$, the perturbed pivot $D_t=D+tAJ$ has the old Smith digits and inverse entries of valuation at least $-h$. The two cross blocks eliminate integrally. The Schur factor is exactly $tB(I-tJ D_t^{-1}A)$, with the last factor congruent to the identity modulo 2 by the same bound. The projected-pencil reduction from $C(z)$ uses the commuting Fourier normalization $R$ from that proof. At $a\ge L$ it is already integral: each depth multiplier is $1\bmod2^a$ and the projectors have denominator dividing $2^L$. Its determinant is a unit (product of unit depth multipliers), so congruence of the whole matrix to the identity is not necessary. The multiplier congruence also holds for $a=1$, because $v_2(z^2-1)\ge a+1$ for odd $z$ (the case $z=1$ has zero difference). Finally $a\ge3\lfloor L/2\rfloor+1$ satisfies both requirements and $a>h$, so the returning exponents and old ones do not interleave.

## Replay

Use the code defining `cert` in [Hardy's replay](./hardy_dyadic_wedge_stationary_minus_one_smith_specialization_20261211.md#replay), without the final for-loop, followed by this check. It tests 224 parameter choices with $L\le7$ and compares to independent high-precision signatures.

```js
for(let L=1;L<=7;L++){
 const old=cert(L,-1n,64),h=old.at(-1),ref=4*L+5;
 const g=cert(L,(1n<<BigInt(ref))-1n,64).slice(old.length).map(x=>x-ref);
 const gamma=Math.floor(L/2)+1,cut=Math.max(L,h+1,L+h+1-gamma);
 if(cut!==3*Math.floor(L/2)+1)throw Error("cut");
 for(let a=cut;a<=cut+1;a++)for(let u=1;u<32;u+=2){
  const x=cert(L,(BigInt(u)<<BigInt(a))-1n,64);
  const w=[...old,...g.map(v=>v+a)].sort((a,b)=>a-b);
  if(String(w)!==String(x))throw Error([L,a,u]);
 }
}
```
