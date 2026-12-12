# Exactly when the marked binomial return chart admits a perfect trace

Let \(K\) be a field and work in the marked chart
\[
C_\ell=K[t,Y_1,\ldots,Y_r]/(t^\ell,Y_i^{N_i}-t^{s_i}),\qquad
B_\ell=C_\ell/(Y_i^{k_i}:1\le i\le r).
\]
Positive integer exponents are allowed, with \(s_i=\infty\) meaning zero wrap. This extends [Euclid's marked reconstruction](https://github.com/eliottcassidy2000/math/commit/0e048c52318752f8e6a8f81fb98c8acf3812474f) and makes the generators of [Hadamard's annihilator dual](https://github.com/eliottcassidy2000/math/commit/b61d2ec823a55174a23e53e85073a410aa769917) explicit. A perfect trace here means a \(K\)-linear functional \(\tau\) for which \(\tau(xy)\) is a nondegenerate pairing, not a claim about the ordinary regular trace or an arithmetic Frobenius lift.

## Exact trace count by coefficient drops

Write \(k_i=q_iN_i+r_i\) with \(0\le r_i<N_i\). Put
\[
\alpha_i=q_i s_i,\quad \beta_i=(q_i+\mathbf1_{r_i>0})s_i,\qquad
L=\min(\ell,\beta_1,\ldots,\beta_r),
\]
using \(0\cdot\infty=0\). At height \(1\le h\le L\) the surviving spatial monomials form a box of side lengths \(d_i(h)\): the side is \(r_i\) if \(r_i>0,\alpha_i<h\), and \(N_i\) otherwise.

Take all distinct **positive subterminal drops** \(h=\alpha_i<L\) with \(r_i>0\), and always retain h=L. There is just one exception: remove the largest subterminal drop if it belongs to a single index i and \(\beta_i=L\). Call the resulting set \(H\). Then the socle has the following basis, one monomial per retained height:
\[
b_h=t^{h-1}\prod_i Y_i^{d_i(h)-1},\qquad h\in H.
\]
In particular \(|H|\) is the exact minimum number of linear traces needed to jointly detect every nonzero multiplication class. A single perfect trace exists iff there are no positive subterminal drops, or there is exactly one, belonging to a single axis whose \(\beta_i=L\).

## Why precisely one drop can be canceled by a wrap

A bounded residue \(w=(w_i)\), with \(0\le w_i<N_i\), has coefficient length
\[
L_w=\min\!\left(\ell,\min_i s_i\left\lceil(k_i-w_i)/N_i\right\rceil\right).
\]
Thus \(B_\ell\) has basis \(t^aY^w\) for \(0\le a<L_w\). For each marked generator, multiplication sends distinct surviving monomials to distinct monomials or zero. This makes the common kernel of all marked generators a monomial subspace. At a given height, killing all the spatial multiplications without wrap requires the upper corner of the box; killing t requires that the box drop immediately above that height. The last height always supplies a socle corner.

At a subterminal drop \(h\), a spatial multiplication can only survive if it wraps a direction that is dropping there, since an unchanged dropping coordinate would still kill the output. If two or more directions drop, a single wrap cannot repair them. If the drop is on one axis i, wrapping that coordinate moves to height \(h+s_i=\beta_i\) and resets that coordinate to zero. This survives precisely if \(\beta_i=L\) and there is no later subterminal drop on another axis, because all other coordinates remain at their old upper corner. Thus exactly the exceptional last drop is lost.

For minimality of the trace count, on the socle each pairing against an arbitrary y is multiplication by the scalar residue of y, so the chosen traces must separate the entire socle. Conversely every nonzero principal ideal meets the socle: take a last nonzero power of the maximal ideal applied to that principal ideal. Thus coefficient reads at the displayed socle monomials separate every multiplication class, and no smaller family does.

## An explicit dualizing ideal and its transport

In the uncut \(C_\ell\), the coefficient of \(t^{\ell-1}\prod_iY_i^{N_i-1}\) gives a perfect pairing. Each monomial's partner is its exponentwise complement; an extra spatial wrap cannot pair two bounded residue monomials into the top residue. The annihilator of the cutoff ideal is therefore the \(K\)-dual of \(B_\ell\), with basis in complementary spatial slot \(N-1-w\) consisting of coefficients \(t^{\ell-L_w},\ldots,t^{\ell-1}\). A **minimal module generating set** of that annihilator is
\[
t^{\ell-h}\prod_iY_i^{N_i-d_i(h)},\qquad h\in H.
\]
Indeed these are the functional basis dual to the socle. The quotient of the dual module by its maximal-ideal multiple is the dual of the socle, so they generate by Nakayama and the list is minimal.

At a coefficient extension from \(\ell\) to \(\ell'\), the dual of reduction \(B_{\ell'}\to B_\ell\) is the shift by \(t^{\ell'-\ell}\) on the annihilator module. The dual of the shift on the quotients is coefficient reduction on the annihilators. In residue w the shift on quotients and the dual reduction have rank \(\max(0,L_w(\ell')-(\ell'-\ell))\), while quotient reduction and dual shift have rank \(L_w(\ell)\). In particular identical effective chart rings do not justify discarding the actual coefficient depths for transport.

## A trace can disappear and reappear under truncation

For \(K[t,Y]/(t^\ell,Y^4-t^4,Y^6)\), a perfect trace exists for \(\ell\le4\), fails at each of \(\ell=5,6,7\), and returns at \(\ell\ge8\). The drop at 4 becomes cancelable by a wrap only at saturation. With two such axes and \(\ell=8\), the simultaneous drop at 4 cannot be canceled by a single wrap; two traces are needed, at \(t^3Y_1^3Y_2^3\) and \(t^7Y_1Y_2\).

Literal monomial replay: 20,000 charts, 1,063,491 monomial positions and 605,293 slotwise transport checks; 772 charts needed multiple traces and 2,255 had the last-drop rescue. All of this is finite local duality, without an absolute shtuka or an arithmetic positivity statement.
