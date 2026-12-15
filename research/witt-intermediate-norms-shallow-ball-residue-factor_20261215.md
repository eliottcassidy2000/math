# Intermediate norm compatibility does not need a deep logarithm

The [deep power-ball norm theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5898061c9f0adf604fa9f3c030e0baf60b841d79/sources/witt-multiple-intermediate-norms-exact-unequal-fibers.md) computes named intermediate norms in a ball above the logarithm threshold. Its compatibility and dimension law hold **in every principal-unit ball, starting at depth one**. Also, with no initial ball restriction an exact, separate residue-field factor accounts for the whole unit group. These extensions concern the norm test, not whether a shallow ball passes a power test.

Let \(L/F\) be unramified cyclic of degree \(h\) over a complete local field, with common uniformizer \(\pi\) and base residue size \(q\). Write \(F_d\) for the degree-\(d\) intermediate field. For \(i=1,\ldots,s\), require the norm to \(F_{d_i}\) to equal \(\lambda_i\bmod\pi^{\ell_i}\), with \(\ell_i\ge1\), and count units modulo \(\pi^M\), \(M\ge\max\ell_i\). The pairwise necessary and sufficient comparisons are
\[
 N_{F_{d_i}/F_g}(\lambda_i)\equiv
 N_{F_{d_j}/F_g}(\lambda_j)\pmod{\pi^{\min(\ell_i,\ell_j)}},
 \quad g=\gcd(d_i,d_j).
\]

* On a prescribed ball \(u_0(1+\pi^r\mathcal O_L)\), \(1\le r\le M\), additionally require \(N(u_0)\) to match each target through \(\min(r,\ell_i)\). Then the exact number is
\[
 q^{\sum_{c\mid h}\varphi(c)\bigl(M-\max(\{r\}\cup\{\ell_i:c\mid d_i\})\bigr)} .
\]
* On the whole unit group there is no seed requirement. Use \(r=1\) in the preceding exponent and multiply by
\[
 \frac{q^h-1}{\operatorname{lcm}_i(q^{d_i}-1)} .
\]
This factor may differ from a degree-of-extension ratio, and depends on the *union* of the multiplicative residue tests.

## The digit-by-digit lift

After a partial solution at precision \(t\ge1\), correct it by multiplication with \(1+\pi^t x\). Modulo \(\pi^{t+1}\) the correction in each norm equals
\[
 1+\pi^t\operatorname{Tr}_{\mathbf F_{q^h}/\mathbf F_{q^{d_i}}}(\bar x).
\]
Cross terms are multiples of \(\pi^{2t}\), so this is valid already at depth one, including in wild residue characteristic. Divide targets by the current norm and read the next required digit only for indices with \(\ell_i>t\). Pairwise norm compatibility forces their next-digit residues to agree on traces down to each gcd field, since the lower precisions already agree with the current solution.

Use a normal residue basis and its trace bases, as in the cited divisor-index theorem. In those coordinates trace is pushforward on \(\mathbb Z/h\to\mathbb Z/d\). The integral CRT tensor splitting of those pushforwards is valid over the residue field too: the individual kernels at each prime-power level have ranks \(\varphi(p^j)\). Thus the piece indexed by \(c\mid h\) of dimension \(\varphi(c)\) is read by precisely the active fields with \(c\mid d_i\). The pairwise overlap comparisons are enough to solve for all wanted pieces, and all others are free. This gives a compatible next digit and \(q\) raised to the number of free dimensions possible lifts. Multiply over \(t=r,\ldots,M-1\) for the displayed exponent. This proof uses only the first-order norm on each successive layer; in particular it never divides by \(h\) or invokes a logarithm on shallow units. For the normal basis input compare [the finite-field normal basis theorem](https://doi.org/10.1090/S0025-5718-88-09327-3).

## Residue layer

Pick a generator \(g_L\) of \(\mathbf F_{q^h}^\times\), and for each \(d\) use its norm \(g_d\) as generator of the corresponding residue units. These generators are compatible under every further intermediate norm. If the target residue has exponent \(a_i\) with respect to \(g_{d_i}\), the first lift asks for \(a\equiv a_i\bmod(q^{d_i}-1)\). The pair tests are exactly generalized CRT consistency, because \(\gcd(q^{d_i}-1,q^{d_j}-1)=q^{\gcd(d_i,d_j)}-1\). The number of solutions mod \(q^h-1\) is the displayed residue factor. Start the digit-by-digit induction at each such residue.

For example, the degree-30 norms to degrees 6, 10 and 15 can be matched from a prescribed residue through the **first** principal-unit digit with exactly \(q^8\) choices when compatible, even over a ramified base where no logarithm is available there. For whole units multiply by \((q^{30}-1)/\operatorname{lcm}(q^6-1,q^{10}-1,q^{15}-1)\). The arithmetic log preparation of an exact power ball is a separate constraint. This lemma does not infer an unramified coefficient action or a common scalar repair from the released Witt-frame completion.
