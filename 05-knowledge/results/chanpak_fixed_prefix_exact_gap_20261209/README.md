# Exact arc-flip gaps in every congruence class, at every scale

**All-order theorem.** Fix a positive integer \(d\), a modulus \(M\), and an odd target reading \(\rho\) (modulo an odd \(M\), any residue). The one-apex-over-transitive-spine family contains strong tournaments \(T_0,T_1\) that differ by one physical apex arc and satisfy
\[
H(T_1)-H(T_0)=2d,\qquad H(T_0)\equiv\rho\pmod M.
\]
Moreover, above and below each sufficiently large real \(X\) there are such seams with both endpoints within \(O_{d,M}(\sqrt X)\) of \(X\). All compatible residue requests and any finite list of prescribed gaps can be put at the same order, agreeing on every arc except a bounded central band of apex spokes. This does not give exact placement at \(X\). In this one-apex single-spoke model the \(\sqrt X\) uniform scale is optimal, even before requiring a residue.

## 1. The split reader

Read the apex contacts as a binary word, with 1 meaning the apex beats the spine vertex. Put \(f(t)=H(t)-1\) for the ordinary binary address; initial zero padding does not change it. Appending \(b\) changes \(t\) to \(2t+b\) and adds \((1-b)(t+[t\text{ odd}])\) to \(f\). One may prove the formula by extending the transitive spine, or by counting the odd cycles through the apex. The latter proof uses the [Grinberg–Stanley tournament specialization](https://arxiv.org/abs/2307.05569): each nonempty collection is one odd cycle, since all cycles contain the apex. An inversion at distance \(j\) contributes \(2^{j-1}+[j=1]\) to \(f\) by choosing an even number of vertices between its endpoints and counting the adjacent case separately. For \(j\ge2\) the apex and two endpoints give three vertices, so the intermediate subset must have even size. Its \(2^{j-2}\) choices have weight two; for \(j=1\) the empty subset is the only choice.

If \(L\,b\,R\) is the spoke word, write \(u=\mathrm{bin}(L)\), \(w=\mathrm{bin}(\mathrm{revcomp}(R))\). The two readings, before and after flipping the marked spoke, are
\[
H_0=1+2uw+f(u)+f(w)+u+[u\text{ odd}],\quad
H_1=1+2uw+f(u)+f(w)+w+[w\text{ odd}].
\]
The cross-inversions factor as \(2uw\); the inversions within a flank are unchanged by reversal and complement together. Hence the gap is \(w+[w\text{ odd}]-u-[u\text{ odd}]\). These formulas are inherited, as are the odd-clock generators below. The new point is to lift both the gap and the lower count at a fixed width behind **any** high prefix.

For an \(\ell\)-bit suffix \(V\), integer \(v=\mathrm{bin}(V)\) and reversed-complement integer \(z\), the same inversion accounting gives
\[
f(2^\ell t+v)=f(t)+zt+f(v)+[V\text{ starts with }0][t\text{ odd}].
\tag{1}
\]
Thus a local replacement has one smaller carry bit, not a full new independent address.

## 2. Fixed-width joint lift of address and even reading

Let \(N=2^k m\), \(k\ge2\), \(m\) odd. There is a fixed width \(B=B(N)\) such that behind every binary prefix \(P\) with leading 1 we can append exactly \(B\) bits to obtain \(t\equiv0\bmod N\) and any prescribed **even** \(f(t)\bmod N\).

**Odd component.** Write \(r=\mathrm{ord}_{m}(2)\), using \(r=1\) if \(m=1\). First append one bit 1 to \(P\), so the address is odd. For \(x=t+1\), the words \(1,01,001\) act on \((x,f)\) as the permutations
\[
B_1=(2x,f),\quad A=(4x-2,f+x),\quad D=(8x-6,f+3x-2).
\]
Record also the elapsed length modulo \(r\). Inverses can be implemented by positive powers in this finite permutation group. Its zero-length subgroup contains \(C=A B_1^{-2}\) and \(F=D B_1^{-3}\), acting by \((x-2,f+x/4)\) and \((x-6,f+3x/8-2)\). Direct composition gives \(Z=F C F^{-1} C^{-1}\) and \(E=C^3F^{-1}\), both fixing \(x\) and translating \(f\), respectively by \(3/4\) and \((3x+22)/8\). At fixed \(x\), \(E^2 Z^{-x}\) translates by \(22/4\); \(15\cdot3-2\cdot22=1\), so there is a unit translation. Since \(C\) translates \(x\) by \(-2\), all \((x,f,0)\) are accessible from every \((x_0,f_0,0)\), including if \(3\mid m\). BFS uses \(m^2 r\) states and each gate uses at most three bits. Thus every required route can be padded with copies of \(1^r\) to bit width \(3m^2r\). The padding does not change the state. For \(m=1\) omit the odd-stage gate word. Select \(x=1\bmod m\) and offset \(f\) by \(-1\) relative to the desired value. Then append \(0^k\). This gives \(t=0\bmod N\), and \(f\) reaches the desired odd-modulus class, because the append adds \((2^k-1)t_{\rm old}+1\).

**Dyadic component.** For each \(1\le j<k\) let \(V_j=1\,0^j\,1\,0^L\), with \(L\ge k\) as small as possible subject to its total length \(\ell_j\equiv0\bmod r\), and let \(W_j=0^{\ell_j}\). At \(t=0\bmod 2^k\), \(V_j\) adds \(-2^j\bmod 2^k\) to \(f\): its head is \(a=2^{j+1}+1\) with \(f(a)=2^j\), and the final zeros give \(f(a)-a+1\equiv-2^j\). Equation (1) proves the same increment from every such input. \(W_j\) adds nothing. Both keep the address zero modulo \(2^k\).

Modulo \(m\), each packet has the form \((t,f)\mapsto(t+v,f+zt+c)\) on even inputs by (1) and \(2^{\ell_j}=1\bmod m\). Its \(m\)-th power is the identity there: the increments are \(mv\) and \(mzt+mc+zv\,m(m-1)/2\). All intervening addresses remain even. Now at slot \(j\) select \(V_j^m\) or \(W_j^m\), both the same width. The increments \(-m2^j\) for the chosen slots give exactly all even residues modulo \(2^k\), since \(m\) is odd. This is a literal binary digit selector, not a search through dyadic lifts. It costs \(O(mk(k+r))\) bits, not exponentially many in \(k\). Total \(B\le1+3m^2r+k+m\sum_{j=1}^{k-1}\ell_j\).

## 3. Fix the lower count without moving the gap

Replace \(M\) by \(N=\mathrm{lcm}(4,M)\). Fix \(d\ge1\). Choose \(S\ge d\) with \(S\equiv1\) or \(3\bmod8\), and \(S-d\le5\). Set \(a=2(S-d)\). Use either \(b=2S\) or \(2S-1\); in both cases \(b+[b\text{ odd}]-a=2d\). Fix \(s\ge1\) so \(a,b<2^s\), and take
\[
u=2^st+a,\qquad w=2^st+b .
\]
With the joint lift in §2, the gap is exact and (1) gives
\[
H_0(u,w)\equiv H_0(a,b)+2 f(t)\pmod N.
\]
The two options for \(b\) differ by precisely 2 in their \(H_0(a,b)\) residue modulo 4. To see this, \(a\) is even, so \(2a(b-b')\) is divisible by 4. Write \(S=2q+1\); then \(f(2S)-f(2S-1)=q+2-[q\text{ odd}]\), which is \(2\bmod4\) when \(q=0,1\bmod4\). Choose the correct class modulo 4 first and then the even \(f(t)\) value for the remaining congruence. This also works for \(d=1\) and for any shared modulus divisible by \(3,5,7,19,37\). There is no even-total assertion.

For \(t>0\) the left word begins with 1 and the right word ends with 0, giving a directed spanning cycle through the apex and along the spine in both orientations. For fixed \(P\), choose common \(s,B,N\) for any finite list of requests by taking a common modulus and sufficient low bits. All pairs have identical flank lengths. On both ends the outer contacts are fixed by the common prefix and its reversed complement, so only the middle \(2(s+B)+1\) spokes can vary. The common spine also has the same named comparisons throughout.

**Height bound.** Varying \(P\) gives a working address \(t\) in each dyadic block \([2^B P,2^B(P+1))\), with no missing blocks. Since \(0\le f(t)\le t\) by the recurrence, the lower reading is \(2^{2s+1}t^2+O_d(2^s t+1)\). Take address blocks a bounded number of positions to either side of the square-root scale, with a sufficient fixed buffer for the linear term and the gap. Their endpoint counts bracket \(X\) at the claimed distance; this uses at most a constant number of inverse target operations, rather than searching for a modular orbit at absolute height \(X\).

**Sharp boundary.** Conversely for any such single-spoke seam of gap \(2d\), exchange the two flanks if necessary to make \(H_0\) the lower count. Then \(|w-u|\le2d+1\). If \(H_0\le X\), the nonnegative terms and \(2uw\) imply \(u=O_d(\sqrt X+1)\). For each \(u\) there are at most two \(w\)'s. Thus the set of lower readings up to \(X\) has size \(O_d(\sqrt X)\), which forces gaps \(\Omega_d(\sqrt X)\) somewhere in \([X,2X]\) for every sufficiently large \(X\). A larger modulus at a fixed gap cannot fix this geometry. An exact Chan–Pak selector must change the shape of the core or combine separate readings, not just continue increasing the precision of this one-spoke clock.

## Connections and checks

- The earlier [one-apex odd-clock construction](../session179_niche_methods_20261104/spectrum/REPORT.md) settles unmarked odd-modulus coverage. The [single-spoke split](../chanpak_exponent31_seams_20261122/README.md) places a fixed exact gap on a balanced parabola. Use the zero-length modular action from the former *inside the shared high bits* of both flanks of the latter. Neither single result gives the joint lift above.
- This is the tournament analogue of the conditional Ferrers carry and the synchronized base-decimal controls: set the high address first, then use a carry packet whose other clock is exactly unchanged. The [Aliquot-20 decoder](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) uses delayed phase reads; here the modular clock is an encoder and the dyadic high prefix stays literal. The \(m\)-fold packet is a nontrivial integral translation even though invisible on the odd clock, as in the mod-7/mod-49 distinction.
- The two ends have complementary geometry but the mod-4 correction is not symmetry averaging: the choice \(2S-1\) versus \(2S\) is a genuine alternate physical contact. Keeping that conditional choice is the reason a modular theorem for odd moduli can extend to all moduli.
- This goes beyond "some seam somewhere" by prescribing an arbitrary high prefix and proving a matching height limitation. It is not a census, an exact spectrum proof, or a new exclusion. The [Chan–Pak conjecture is stated in §8 of the original counting-coincidences paper](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). For an exact inverse within this model, test the bounded number of integers \(u\) within \(O_d(1)\) of \(\sqrt{X/2}\) and the at most two matching \(w\)'s; the split formula proves that no other address can give \(H_0=X\).

There is also a local counting obstruction to turning this result into equality by increasing the modulus. For \(0\le R\le X/2\), the interval \([X-R,X+R]\) contains lower readings from only \(O_d(1+R/\sqrt X)\) possible integer addresses: use \(H_0=2u^2+O_d(u+1)\) and subtract the two square-root bounds. Each address gives at most two readings. Therefore a window carrying every odd congruence class must have \(R=\Omega_d(M\sqrt X)\) whenever \(M\) exceeds a fixed constant and \(R\le X/2\). In this model a proof cannot simply choose a modulus larger than the radius. A next goal is to find a second physical cut that supplies an independent local correction.

Run [the replay](replay.js) with Node. The exact checks cover 1,022 direct adjacency-subset-DP comparisons and 972 fixed-prefix modular seams. The finite checks audit the branches; the all-order result uses the proof above.
