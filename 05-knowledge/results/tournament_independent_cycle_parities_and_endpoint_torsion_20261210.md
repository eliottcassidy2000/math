# Program odd-cycle parity and endpoint torsion in the same strong tournament

The [antipalindromic apex](tournament_oddcyle_parity_pascal_realization_and_integral_basis_20261210.md) programs cycle parities, while the [marked endpoint construction](tournament_arbitrary_endpoint_totals_modular_nullity_20261210.md) programs modular nullity. These operations can be combined without overwriting the parities. The key is that every cycle accessing an inserted chain must pass through the same old marked vertex, and selecting \(t\) chain sites contributes a common binomial factor.

**Result.** Given \(M\ge1,\ R\ge1\), and any \(R\) prescribed parities of the directed cycle counts of lengths \(3,5,\ldots,2R+1\), there is a strong seed of order
\[
 2\big(R+2+\lfloor\log_2 M\rfloor\big)+1
\]
with those parities and with exactly \(M\) Hamiltonian paths ending at a specified vertex. Inserting a chain of length \(L\), where \(L\) is any positive multiple of \(2^{\lfloor\log_2(2R-1)\rfloor+1}\), keeps every programmed parity. The new strong tournament has \(L\) independent coordinate null directions modulo \(M\) (if \(M\ge2\)), and its endpoint cokernel contains the direct summand \((\mathbb Z/M)^{L-1}\).

## Independent parts of the Pascal address

Set \(j=2+\lfloor\log_2 M\rfloor\) and \(m=R+j\). Take a transitive spine of length \(2m\) with antipalindromic apex flags \(b_r=1-b_{2m+1-r}\), now indexed starting at \(1\). Set \(b_1=1\); then \(b_{2m}=0\) and the displayed apex–spine cycle makes the seed strong. The endpoint total at spine vertex \(j\) is
\[
 A_j=2^{j-2}+b_j+\sum_{r=2}^{j-1}2^{j-r-1}b_r.
\]
Set \(b_j=0\) and choose \(b_2,\ldots,b_{j-1}\) to be the binary digits of \(M-2^{j-2}\), interpreted as zero when \(j=2\). These flags do not use either of the last \(R\) free flags \(b_{j+1},\ldots,b_m\).

In the Pascal formula for the low cycle parities, the last \(R\) free flags carry \(h=m-r=R-1,\ldots,0\). Their matrix on \(c_3,c_5,\ldots,c_{2R+1}\) is \(\binom h\ell\bmod2\), \(0\le h,\ell<R\). Its diagonal is one. So subtract the known contribution of the first \(j\) flags and solve this triangle to match any low-parity target exactly, without changing \(A_j\).

## Chain insertion preserves the small packing data

Insert \(P_1\to\cdots\to P_L\) at the marked \(v=j\) as in the [outgoing-saturated insertion theorem](tournament_chain_insertion_outgoing_saturation_correction_20261210.md). Every directed cycle touching the chain uses \(v\), the only old entrance. It visits its selected chain vertices in one increasing run. After exiting to an old vertex, its remaining old vertices form a directed path ending at \(v\); no assumption about the original outgoing arc of \(v\) is needed. If \(D_s(v)\) is the number of \(s\)-vertex directed paths ending at \(v\) in the old tournament, the exact unweighted insertion formula is
\[
 c_\ell(T_L)-c_\ell(T)=\sum_{t=1}^{\ell-2}\binom Lt\,D_{\ell-t}(v).
\]
In particular \(D_{|T|}(v)=M\). The same binomial factor holds for any specified odd-cycle-packing type: fix the number \(t\) of chain vertices used, choose those vertices, and then count on that induced ordered subchain. At most one cycle of a disjoint packing can touch it, and that cycle uses at least two old vertices. Thus for a type using at most \(W\) vertices, all correction terms have \(1\le t\le W-2\).

For any \(s\ge1\) and such \(t\),
\[
 v_2\!\binom Lt\ \ge\ v_2(L)-v_2(t).
\]
This follows from \(t\binom Lt=L\binom{L-1}{t-1}\) for \(1\le t\le L\), with a zero binomial coefficient otherwise. Hence if \(v_2(L)\ge s+\lfloor\log_2(W-2)\rfloor\), *every* packing type of used size at most \(W\) survives mod \(2^s\). The claimed preservation takes \(W=2R+1,s=1\), and the independent modular null directions and integral summands follow from the corrected insertion block with \(A=M\). So the modular torsion and the low-cycle readings can vary independently in one strong tournament, without needing to ignore either at the gluing step.
