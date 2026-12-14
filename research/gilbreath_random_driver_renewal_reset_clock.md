# Random fold drivers have a renewal clock and a finite reset correction

A [prescribed periodic driver word](https://github.com/eliottcassidy2000/math/commit/20ab0eeb362b28ac9fa8b6518474fe01cc38aee0) can have a permanent same-parity trap even if its letters have gcd one. In contrast, iid sampling of a finite gcd-one driver alphabet resets every fixed parity interval almost surely. For a large entrance deficit, the reset time is a renewal crossing plus a bounded-in-distribution correction which has an explicit limiting mean.

**Model.** Drivers \(E_i\) are iid in \(\{0,\dots,C\}\), where \(C\ge1\) is the maximum of the support and the positive supported integers have gcd one. Write \(\mu=\mathbb EE_i>0\), \(\sigma^2=\operatorname{Var} E_i\). From \(I_d=\{d\bmod2,d\bmod2+2,\ldots,d\}\), let \(T_d\) be the first fold count with singleton image. Put \(D=2C\), and for \(b\le D\) let \(m_b=\mathbb E T_b\) in the same model. Then for some \(\rho<1\) depending only on the alphabet and probabilities,
\[
 \mathbb E T_d=\frac d\mu+
 \sum_{j=0}^{C-1}\frac{\Pr(E_i>j)}{\mu}
       \left(m_{D-j}-\frac{D-j}{\mu}\right)+O(\rho^d).
\]
If \(\sigma>0\), the centered reset time divided by \(\sqrt d\) converges to a normal with variance \(\sigma^2/\mu^3\). The finite correction can be computed exactly for rational probabilities.

## Why there is a finite clock at the bottom

For intervals with endpoints in \([0,D]\), every fold stays in this box. There are finitely many intervals, and the exact two-endpoint update makes them a finite Markov chain with singleton states absorbing. The [gcd synchronization theorem](https://github.com/eliottcassidy2000/math/commit/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03) supplies a reset word for each such interval (gcd one divides every midpoint); equivalently use the [signed-residue quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/508305e3ae86343538af39e104d4b35d1ae2df9e/abstract-concepts/gilbreath-selectable-fold-exact-signed-residue-quotient.md). Since each letter used has positive probability and there are finitely many states, there are uniform constants \(L,\epsilon>0\) such that the next \(L\) draws reset with probability at least \(\epsilon\) from every state. Thus the bottom clock has an exponential tail, uniformly in its entrance state. The finite expectation vector is the unique solution of \(m=1+P m\) on transient states, with value zero for singleton states.

## Renewal before the bottom clock

If the current ceiling \(b>D\), an allowed fold sends the entire current normalized parity interval \(I_b\) to \(I_{b-E_i}\): the upper endpoint dominates the reflected lower endpoint, and the bottom is still a parity representative. Thus for \(n=d-D>0\), the entrance time is exactly
\[
 \tau=\min\{k:E_1+\cdots+E_k\ge n\},\qquad
 J=E_1+\cdots+E_\tau-n\in\{0,\dots,C-1\}.
\]
The remaining state is \(I_{D-J}\), and the future draws are independent of the entrance transcript. Wald's identity gives \(\mu\mathbb E\tau=d-D+\mathbb EJ\).

For completeness, let \(u_\ell=\sum_{k\ge0}\Pr(E_1+\cdots+E_k=\ell)\), zero at negative \(\ell\). Its generating series is \(1/(1-\sum_e\Pr(E_i=e)z^e)\). The unit-disk pole is simple at 1, and there are no other closed-unit-disk poles: equality in the triangle bound forces \(z^e=1\) for every supported positive \(e\), and their gcd is one. Hence \(u_\ell=1/\mu+O(\rho^\ell)\). The last step into the box gives \(\Pr(J=j)=\sum_{e>j}\Pr(E_i=e)u_{n+j-e}\), so the limiting weights are exactly \(\Pr(E_i>j)/\mu\). Adding the conditional mean \(m_{D-j}\) proves the expansion.

The [renewal central limit argument](https://ocw.mit.edu/courses/6-262-discrete-stochastic-processes-spring-2011/931ffa0940899c27f34b71ad64fd6a7f0_MIT6_262S11_chap04.pdf) can be seen directly: \(\tau\le k\) iff the sum at time \(k\) crosses \(n\), and the iid sum CLT with \(k=n/\mu+x\sqrt{n}\) gives the stated variance. The bottom time is uniformly exponentially tight and vanishes on the \(\sqrt d\) scale.

**Example.** For the fair iid alphabet \(\{1,3\}\), \(C=3,\mu=2,\sigma^2=1\). The exact bottom means are \(m_6=11/2,m_5=5,m_4=5\); the overshoot probabilities tend to \(1/2,1/4,1/4\). Thus \(\mathbb E T_d=d/2+21/8+O(\rho^d)\), with limiting variance \(1/8\) under the stated normalization. In contrast the same letters in the prescribed repeating order \((1,3)\) fail to merge some odd-rail pairs forever. This result is a benchmark for a random-driver model. It does not infer iid sampling, mixing, or any reset from the actual prime difference array.
