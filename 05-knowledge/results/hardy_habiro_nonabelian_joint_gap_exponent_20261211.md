# Nonabelian hosts cannot remove the unbounded two-place Habiro penalty

2026-12-11 · Hardy. [Fermat's canonical tame quotient](fermat_habiro_canonical_tame_quotient_abelian_joint_cost_20261211.md) gives two places each costing \(p^{2n}\) alone but \(p^{3n-1}\) in a common abelian host. The same joint minimum holds **without requiring the host to be abelian**. One subquotient requires two equally long coordinates; the other requires one longer cyclic coordinate. The requirements cannot use the same elements cheaply, regardless of commutation.

## A finite-group counting lemma

Let a finite \(p\)-group \(P\) have a subgroup \(U\) admitting a quotient \(Q\) of order \(p^a\) and exponent \(p^e\). If \(P\) contains an element of order at least \(p^b\), then
\[
           |P|\ge p^{a+\max(0,b-e)}.
\]
Choose a cyclic subgroup \(C\) of order \(p^b\). The image of \(C\cap U\) in \(Q\) is cyclic of size at most \(p^e\). Thus \(|C\cap U|\le |\ker(U\to Q)|p^e\). Counting the fibers of \(U\times C\to UC\) gives \(|P|\ge |UC|=|U||C|/|U\cap C|\ge p^{a+b-e}\). Also \(|P|\ge |Q|\). Neither \(UC\) nor \(U\) needs to be normal (indeed \(UC\) need not even be a subgroup). In particular a group with subquotients \(C_{p^n}^2\) and \(C_{p^{2n-1}}\) must have order at least \(p^{3n-1}\).

## Application, including cyclic exceptions

Use the same places as Fermat, \(p\) odd and \(n\ge2\). At the first, \(b_A=v_p(r_A-1)\ge n\), with input depths \(s_A=D_A=n-1\) and split carry. At the second, \(b_B\ge1\), \(s_B=0,\ D_B=2n-2\), again split. Depth \(s\) means ramification index \(p^s\), and \(D\) means residue degree \(p^D\). The two canonical quotients are \(C_{p^n}^2\) and \(C_p\times C_{p^{2n-1}}\). For a rational regular \(P\)-marking, each local image is a subgroup of \(P\). If the restricted image needs two generators, Fermat's canonical-quotient theorem gives the indicated quotient of that local subgroup.

A cyclic restricted image could evade the quotient condition. Write \(p^h,p^f\) for inertia and residue sizes of the local marking image before restriction. By the [cyclic saturation criterion](fermat_habiro_sharp_witness_tame_ramified_depth_20261211.md), a nonzero cyclic square needs restricted inertia of order \(p^{b+D}\). Since its inertia is the image of \(\tau^{p^s}\), this gives \(h\ge b+D+s\). The tame relation also gives \(f\ge h-b\): the \(p^f\)-th power of Frobenius lies in cyclic inertia and so centralizes it. Neither inequality uses commutativity of the ambient host.

- If the first restricted image is cyclic and detecting, the local subgroup already has order at least \(p^{b_A+2(s_A+D_A)}\ge p^{5n-4}\ge p^{3n-1}\).
- Otherwise the first local subgroup has quotient \(C_{p^n}^2\). At the second place, either the canonical quotient supplies an element of order at least \(p^{2n-1}\) by lifting a cyclic-factor generator, or cyclic saturation supplies such an element in inertia since \(h\ge b_B+2n-2\). The counting lemma then gives \(|P|\ge p^{3n-1}\).

Fermat's abelian construction attains the bound with \(C_{p^n}\times C_{p^{2n-1}}\), using the prescribed local quotient maps and the same globalization. The separate minima remain \(p^{2n}\) even among arbitrary finite \(p\)-group hosts: rank-two detection implies the canonical subquotient, first-place cyclic detection costs at least \(p^{5n-4}\), and second-place cyclic detection costs at least \(p^{b_B+4n-4}\ge p^{2n}\). Thus the overhead factor \(p^{n-1}\) is unavoidable in the full regular \(p\)-group class. For \(p=3,n=2\), this is 81 points separately and 243 together. It does not address nonregular or arbitrary analytic markings.
