# Consecutive Gilbreath outputs uniquely minimize the shared mod-4 carry bank

At dyadic depth \(N=2^k\), fix a finite nonempty set \(A\) of output starts. The exact formal count of named correction sites modulo 4 is
\[
 C_k(A)=\sum_{0\le u<2^k}|A+S(u)|,\qquad
 S(u)=\{j:\text{every set bit of }j\text{ is a set bit of }u\}.
\]
See the [consecutive-bank formula](https://github.com/eliottcassidy2000/math/blob/3b7971cbbada3e08fd21f9c76689c1bbfb57c70f/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md) and [skipped-output/pair formula](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md). Arbitrary sets, including irregular skips, are allowed here. If \(k\ge1\) and \(B=|A|\), then
\[
             C_k(A)\ge F_k(B):=C_k(\{0,\ldots,B-1\}),
\]
with equality **only** for intervals of consecutive integers. No assumption about the sign distribution of prime differences is used.

## Parity split, with both overlaps marked

Write \(A=2E\cup(2O+1)\) and put \(f(B)=F_{k-1}(B)\), \(f(0)=0\). Separating the low bit of the Pascal row and then of each physical address gives the exact recursion
\[
 C_k(A)=C_{k-1}(E)+C_{k-1}(O)
       +C_{k-1}(E\cup O)+C_{k-1}(E\cup(O+1)).
\]
For \(u=2v\), only the two separate lanes occur; \(u=2v+1\) adds translated low-bit option 1 and produces the two unions. In particular
\[
  F_k(2m+1)=f(m)+3f(m+1),\qquad
  F_k(2m)=3f(m)+f(m+1)\quad(2m\ge2).
\]
The case \(k=1\) is immediate from \(C_1(A)=|A|+|A+\{0,1\}|\); the second term exceeds \(|A|\) by the number of consecutive components.

## The piecewise linear costs have strictly bounded one-step drop

For any row \(u\), sort its submasks. The union of intervals of length \(B\) based at those submasks has size \(B+\sum_{\text{successive gaps }g}\min(B,g)\), also valid at \(B=0\). Thus \(F_\ell\) is strictly increasing and discretely concave. Write \(D_\ell(g)\) for the count of gaps exactly \(g\) across the first \(2^\ell\) rows. At scale \(M=2^{\ell-1}\), each lower row \(u<M\) is copied twice into row \(M+u\); the gap joining the copies is \(M-u\). Together with the unchanged lower rows this gives
\[
       D_\ell(g)=3D_{\ell-1}(g)+[1\le g\le 2^{\ell-1}].
\]
For \(\Delta f(B)=f(B)-f(B-1)\), the interval formula implies \(\Delta f(B)=2^{k-1}+\sum_{g\ge B}D_{k-1}(g)\). We need \(2\Delta f(B+1)>\Delta f(B)\). Equivalently \(D_\ell(B)<2^\ell+\sum_{g>B}D_\ell(g)\), with \(\ell=k-1\). To see it, write \(D_\ell\) as a sum of uniform indicator intervals \([1,2^{j-1}]\) with weights \(3^{\ell-j}\). Every interval extending beyond \(B\) pays for its own contribution from the tail. The only unpaid term is the interval ending at \(B\), if any. At the last scale that term has weight 1, paid by \(2^\ell\). Otherwise, for \(B\ge4\) the interval ending at \(2B\) has at least three tail positions left after paying for itself, each of weight one third of the unpaid term. For \(B=1,2\) the recursion gives \(\Delta f(1)=3^\ell,\ \Delta f(2)=(3^\ell+1)/2,\ \Delta f(3)=3^{\ell-1}+1\) when \(\ell\ge1\); both inequalities are strict. For \(\ell=0\), \(f(B)=B\).

## Optimization and uniqueness

Induct using the parity recursion. For unequal lane sizes \(a<b\) with \(a+b=B\), both union sizes are at least \(b\). The lower bound is \(f(a)+3f(b)\), concave as a function of \(a\) on \(0\le a\le\lfloor(B-1)/2\rfloor\), so check the two endpoints. At \(a=0\), \(3f(B)>F_k(B)\) for \(B\ge2\): in consecutive strips the two high-half copies overlap in at least one row (take \(u=2^{k-1}-1\) in the lower half, where the joining gap is 1). At the other endpoint for odd \(B\), the lower bound is exactly \(F_k(B)\). For even \(B=2m\), the endpoint has \(a=m-1,b=m+1\), and its excess over \(F_k(B)\) is \(2\Delta f(m+1)-\Delta f(m)>0\). Concavity makes all genuinely unbalanced cases strict.

When \(a=b=m>0\), the two unions cannot both have size \(m\), since that would give \(E=O=O+1\) for a finite nonempty \(O\). Hence their contribution is at least \(f(m)+f(m+1)\), and equality requires one union of size \(m\) and the other of size \(m+1\). In an equality case all nonempty lanes are intervals by induction (we separated \(k=1\)). For even \(B\), equality of one pair forces \(E=O\) or \(E=O+1\); both give exactly a consecutive string of starts. For odd \(B>1\), both unions equal the larger interval; the smaller must lie in the intersection of that interval and its one-step translate, and fills the intersection by its size. This also forces a consecutive string. The one-point case is automatic.

Checked all 18,426 nonempty subsets in windows of size 12 at depths 2 through 16 and size 10 at depths 32 and 64, plus 24,960 lane-size inequalities. The same address optimization applies on any unedited consecutive-prime segment supporting the selected cones. It prices the **named** signed Pascal correction terms, not the minimum over arbitrary nonlinear decoders and not an estimate on what the actual signs do. The [four-zero-tile atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) suggests why folding the two lane marks into one number loses the crucial distinction: one overlap is aligned, the other shifted. The [mod-8 bank](https://github.com/eliottcassidy2000/math/blob/374836938ecc537892a7c99af62d17010808ef14/research/gilbreath_dyadic_mod8_shared_row_one_borrow_20261215.md) admits new addresses, so the mod-4 extremizer proof does not yet settle its mixed-bit optimization.


## All higher carry precisions: wide strips and the terminal layer

Let \(C_{k,b}(A)=\sum_{u<2^k}|A+S_b(u)|\), where \(S_b(u)\) consists of offsets with at most \(b\) Kummer borrows, so \(C_{k,0}=C_k\). For every \(b\ge0\), consecutive starts uniquely minimize \(C_{k,b}\) when \(B\ge2^{k-1}\). Indeed the gaps in each submask row are at most \(2^{k-1}\), so the interval's zero-borrow bank already fills each full row hull. Therefore \(C_{k,b}(I)=C_{k,0}(I)\) for the consecutive interval \(I\), whereas \(C_{k,b}(A)\ge C_{k,0}(A)>C_{k,0}(I)\) for every noninterval. This also proves the same optimizer for the summed bit cost at every precision in the wide regime.

At the terminal address layer \(b\ge k-1\) the optimizer is consecutive for **all** widths, even narrow ones: Kummer subtraction below \(2^k\) can borrow at most \(k-1\) times, so \(S_b(u)=[0,u]\). Sorting \(A\) gives \(|A+[0,u]|=u+1+\sum_g\min(u+1,g)\ge B+u\), with strict inequality for nonintervals already at \(u=1\). This statement concerns that address layer; it does not by itself prove optimality of the sum of earlier bit layers for narrow widths.

An additional exact finite scan found no noninterval ties or improvements at any intermediate borrow layer through \(k=6\) (all nonempty subsets of a 13-address window at \(k\le4\) and an 11-address window for \(k=5,6\)). This does not establish the general narrow-strip optimum. The [all-borrow saturation theorem](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md) gives the exact point where the consecutive interval stops buying new addresses. The remaining optimization asks whether irregular spacing can beat that interval at any intermediate carry layer.
