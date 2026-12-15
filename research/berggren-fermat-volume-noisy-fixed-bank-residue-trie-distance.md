# Noisy Fermat-factor volume banks are exactly a residue-trie problem

The [finite pair criterion](https://github.com/eliottcassidy2000/math/blob/4c9911244a2b7719d85dbb146c7c62867bf8b75a/research/berggren-fermat-volume-finite-clock-bank-pair-criterion.md) says which error-free bank distinguishes the two sheets. It also determines the exact minimum distance of the two sheet codebooks with arbitrary unequal precisions and repeated offsets.

Fix \(p\mid F_k\) and \(e=v_p(F_k)\) in the stable phase range. A report at rung offset \(\ell_i\) reads normalized volume through \(K_i\) digits. Put
\[
b=e+v_p(5)+1,\qquad r_i=\max(0,K_i-b+1),\qquad
B_i=\{g:g\equiv 2^{\ell_i}\bmod p^{r_i}\}.
\]
For \(r_i=0\), \(B_i\) imposes no condition. Treat each report as a separate index, even when equal physical offsets are tested independently. The exact distance is
\[
\boxed{\displaystyle d_{\min}=N-\max_g\#\{i:g\in B_i\}.}
\]
The maximum is found by inserting the residues into a low-digit-first trie and summing report multiplicities along a root-to-leaf path. This does not require constructing the underlying prime-power matrices or sampling the infinite orbit.

**Proof.** Put an edge between two report indices if their pair already determines the sheet. By the [lag depth](https://github.com/eliottcassidy2000/math/blob/bd42650dbc1dcdd8b7dea0ab370e53b49a5eeb0c/research/berggren-all-fermat-factors-volume-lag-inversion-exact-depth.md) this is equivalent to \(B_i\cap B_j=\varnothing\): the pair fails precisely when the two residues agree through their smaller retained depth. The offsets have nonnegative integral representatives; for the backward lag use the \(p\)-adic unit inverse exponent as in the finite pair proof. If two opposite-sheet states agree on some reports, those indices have no edge. Conversely on any edge-free subset the finite pair criterion supplies two opposite-sheet states with exactly that agreement on the subset (and all finite reports are realized in the phase closure by the actual orbit). Pairwise intersecting congruence balls have a common point, since they are nested whenever they intersect. The largest possible agreement set therefore has the size in the displayed formula. Its complement is the exact distance.

It follows that a fixed bank corrects \(f\) erroneous reports and \(s\) erasures iff \(d_{\min}\ge2f+s+1\), with ordinary independent adversarial report errors. A common physical fault corrupting multiple replies simultaneously is a different model.

## Best fixed equal-precision bank

At normalized precision \(K\ge b\), let \(r=K-b+1\). The number of available residue groups is
\[
M=\operatorname{ord}_{p^r}(2)=2^{k+1}p^{\max(0,r-e)}.
\]
This is LTE, including prime factors of composite Fermat numbers. Distribute \(N\) replies as evenly as possible among these \(M\) groups to attain \(d_{\max}=N-\lceil N/M\rceil\); a larger distance is impossible by occupancy. Thus the exact minimum fixed count for \(f\) wrong and \(s\) missing reports is
\[
\left\lceil \frac{M(2f+s+1)}{M-1}\right\rceil.
\]
At 641 and normalized precision two, \(M=64\); four replies at distinct phase offsets correct one wrong answer. A bank of ten two-digit replies all separated by 64 rungs has every report in the same group and has distance zero. One nearby reply raises distance to one, enough for clean recovery but not enough to withstand a lie. The cost difference comes from the ring of available phase offsets, not the height of any prime.
