# Equal-height Tate splices prescribe local torsion cutoffs, not just depths

2026-12-10. The [fixed-field genus-one splice](https://github.com/eliottcassidy2000/math/commit/adfe99cb8236520589f4b6d91a0725663ba96f5d) realizes every sufficiently deep tuple of marked Tate valuations. Its open logarithm lattice also allows arbitrary finite-precision unit information at those places. Combining that fact with the local [integral comparison](https://github.com/eliottcassidy2000/math/commit/6e56fb2bcce2f26594ea8eb2086e1a9576b182c0) gives an exact list of the *first torsion level distinguishing the two underlying Galois modules*, separately for each marked place and each prime dividing the isogeny level. This is not a construction of an absolute shtuka.

## The fixed field supports open local conditions

Take \(m=6\) or \(7\), \(K=\mathbb Q(\zeta_m)\), and a nonempty finite set \(\mathcal S\) of finite places of \(K\) away from \(m\). Use the field \(F\), the specified local embeddings \(F_{P'}=K_P\), and the point family from the fixed-field theorem. In the marked end chart, the logarithms of the point family are dense in a product of open lattices in \(\prod_{P\in\mathcal S}K_P\). The oriented Tate parameter on \(X_0(m^2)\) has a simple zero at the end cusp. By shrinking the local charts, it is an analytic coordinate. Thus there are fixed bounds \(n_{0,P}\) such that any product of nonempty open conditions on \(q_P\) with \(v_P(q_P)\ge n_{0,P}\) is attained by a single point of the family. In particular one can prescribe arbitrary simultaneous depths \(n_P\ge n_{0,P}\) **and** the residues of \(q_P/\pi_P^{n_P}\) to any finite precision one chooses, with \(\pi_P\) a fixed uniformizer.

This uses the existing density proof as stated, not new extension fields for the finer constraints. No change is made to the neighborhood at any coefficient prime, so the same middle-cusp differential indices pay the height cost. A common quadratic twist, if needed, makes both curves split at the marked places without changing their stable heights or their Tate parameters, which are determined by their \(j\)-invariants in the split chart. The periods there are \(q_P,q_P^{m^2}\).

## Exact first distinguishing level at a marked place

Fix one marked completion \(K_P\), let the residue field have size \(Q\), and fix a prime \(\ell\mid m\). Its residue characteristic is not \(\ell\). Write \(n=v_P(q)>0\), \(v=v_\ell(n)\), \(t=v_\ell(Q-1)\). If the \(\ell\)-primary part of the unit residue of \(q/\pi_P^n\) has exponent \(c\in\mathbb Z/\ell^t\mathbb Z\) relative to a generator, put \(s=v_\ell(c)\) for \(c\ne0\), and \(s=\infty\) for \(c=0\). Then
\[
  a=\min(v,s)
\]
is precisely the largest integer such that \(q\in(K_P^\times)^{\ell^a}\). In fact the principal unit group is uniquely \(\ell\)-divisible by Hensel, leaving only the valuation and the cyclic residue unit. Changing the choice of generator does not change \(s\).

The least \(j\ge1\) such that the two underlying \(K_P\)-Galois modules \(E_q[\ell^j]\) and \(E_{q^{m^2}}[\ell^j]\) are **not isomorphic** is \(j=a+1\). For \(j\le a\) both Kummer extensions \(0\to\mu_{\ell^j}\to E[\ell^j]\to\mathbb Z/\ell^j\to0\) split. At \(j=a+1\), \(q^{m^2}\) still has an \(\ell^j\)-th root in \(K_P\) since \(\ell\mid m\), whereas \(q\) does not. There are two ways to rule out an isomorphism even after forgetting the marking of that extension:
- If \(a=v\), inertia acts nontrivially on the first module and trivially on the second. An \(\ell^j\)-th root of a unit exists in the maximal unramified field, by the algebraically closed residue field and Hensel; but \(n\) is not divisible by \(\ell^j\). Cyclotomic inertia is trivial because \(\ell\) differs from the residue characteristic.
- Otherwise \(a=s<v\), so \(a<t\) and \(Q\equiv1\pmod{\ell^{a+1}}\). Both cyclotomic and trivial diagonal characters are trivial modulo \(\ell^{a+1}\), and the second module is trivial. The first has a nonzero unramified Kummer character (the valuation is divisible by \(\ell^{a+1}\), but the unit class is nonzero). Its Frobenius acts by a nontrivial shear.

Thus the full integral distinction can precede the inertia-only distinction, and the alternatives are detectable without a distinguished basis of the finite modules.

## Simultaneous possible profiles and counts

At fixed \(n\) and \(t\) the possible cutoffs \(a=j-1\) are exactly
\[
 \{\,0,1,\ldots,\min(v-1,t-1)\,\}\ \cup\ \{v\}.
\]
The initial range is empty if its upper endpoint is negative. Among the \(Q-1\) possible unit residues the count for an initial-range value \(a\) is \((Q-1)(\ell^{-a}-\ell^{-a-1})\). The count for \(a=v\) is \((Q-1)\ell^{-\min(v,t)}\). These are just the counts of a fixed valuation, or a lower bound on the valuation, in the cyclic \(\ell\)-primary component. Their choices are independent across distinct primes \(\ell\mid m\), by the decomposition of the residue-unit group. Choices at different \(P\)'s are independent by the product of open charts in the splice. Thus every collection of the displayed local cutoffs occurs on equal stable-height pairs over **one field \(F\)**. There is no claim about a uniform distribution of global pairs: the fractions count local unit residues, which are open conditions selectable in that family.

For example at a marked place with residue field \(\mathbb F_{127}\) and any sufficiently deep \(n=72u\) with \(\gcd(u,6)=1\), for \(m=6\), the first 2-power distinction is at level 1 or 4, and the first 3-power distinction is at level 1, 2 or 3. Of the 126 possible unit residues, the counts for the three 3-power choices are \(42,14,7\) for each of the two 2-power choices. This is a direct cyclic-group census:
~~~js
const val=(n,p)=>{if(!n)return Infinity;let k=0;while(n%p===0){n/=p;k++;}return k;};
const C={};
for(let u=0;u<126;u++){
 const i=u%2===0?4:1,j=1+Math.min(2,val(u%9,3));
 C[i+","+j]=(C[i+","+j]??0)+1;
}
for(const i of [1,4])if([1,2,3].map(j=>C[i+","+j]).join()!=="42,14,7")throw Error("profile");
~~~
