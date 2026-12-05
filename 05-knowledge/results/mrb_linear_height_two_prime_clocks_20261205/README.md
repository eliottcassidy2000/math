# A bent MRB zero ladder and a second prime phase

## 1. The zero ladder through a linear range of indices

Use the setup and constants \(r_m,v,c,L=v+c,s,A=1/v-s,B=1/c+s\) of the [fixed-index phase theorem](https://github.com/eliottcassidy2000/math/commit/483d085b5612128b56dc3709eb84683354b95a2b), with even derivative order \(m\), and \(v=u_2-u_7,\ c=u_3-u_2,\ u_n=\log n/n\). The two integrals have equal mass \(I_m\) at \(r_m\). For each fixed \(K>0\), set \(y_j=2\pi j/(Lm)\). There is a simple zero for every \(|j|\le Km\), with the uniform formula
\[
z_{m,j}=r_m+\frac{2\pi i j}{L}
 +\frac1L\log\!\left(\frac{1+i y_j/B}{1-i y_j/A}\right)+O_K(m^{-1}).
\]
The log is continuous from zero on the imaginary axis (use the difference of the principal logs of numerator and denominator). The real part of the correction is
\[
\frac1{2L}\log\left(\frac{1+y_j^2/B^2}{1+y_j^2/A^2}\right).
\]
As \(A<B\), this is strictly negative for \(y_j\ne0\). At fixed \(|j|\) the earlier formula is more precise; at \(|j|\asymp m\) the bending is of order one.

**Endpoint proof.** At the real root normalize the two sides to probabilities of \(X_m,Y_m\) as before. Substitution of \(x=v-\xi/m,\ y=c-\eta/m\) gives endpoint densities within \(O(m^{-1})\) in exponentially weighted \(L^1\) of the independent comparison densities \(A e^{-A\xi}, B e^{-B\eta}\), respectively. Here “independent” is not required probabilistically; the comparison uses one marginal at a time. For a direct estimate, split off the portions outside a fixed endpoint neighborhood (strict exponential gap). Inside, Taylor's theorem against an exponentially decreasing majorant bounds the integrated error by a constant times \(m^{-1}\int_0^\infty(\xi+\xi^2)e^{-\delta \xi}d\xi\), and likewise on the right. The bounded \(O(1)\) term of \(r_m-ms\) has the same effect. This is a uniform endpoint version of [Watson's lemma](https://dlmf.nist.gov/2.4.i).

Thus for bounded \(\Re w\) and \(|\Im w|=O_K(m)\),
\[
I_m^{-1}W^{(m)}(r_m+w)
=e^{-v w}\!\left(\frac A{A-w/m}+O_K(m^{-1})\right)
-e^{c w}\!\left(\frac B{B+w/m}+O_K(m^{-1})\right).
\]
Multiplying by uniformly bounded nonzero factors reduces its zeros locally to
\( e^{Lw}-R(w/m)+O_K(m^{-1})=0\), with \(R(t)=(1+t/B)/(1-t/A)\). Put \(q_j=2\pi i j/L\) and \(w_j^*=q_j+\log R(q_j/m)/L\). The error of this center in the model is \(O_K(1/m)\), and the derivative of the model there is \(L R(q_j/m)+O_K(1/m)\), bounded away from zero. A disk of radius \(C_K/m\) about \(w_j^*\), for suitable fixed \(C_K\), contains exactly one zero by Rouché (compare with the linear model at the center). Centers remain separated because adjacent \(q_j\)'s have fixed spacing and their log corrections differ by \(O_K(1/m)\). This is a local-by-index theorem, not a count of every zero of \(W^{(m)}\) in the entire complex plane.

## 2. When the \(p,p^3,p^2qr\) family loses its common tick

In the earlier [divisor-balance analysis](https://github.com/eliottcassidy2000/math/commit/5a33d4f133900585423f65ef20b624ebd33ddefe), the same three shapes were selected by a divisor condition. Here they expose a different invariant. For distinct primes \(p,q,r\), write \(u(n)=\log(n)/n\). The values \(u(p)\) and \(u(p^3)\) are rational multiples of \(\log p\), hence have a common imaginary period in their exponentials. The least common one is \(2\pi p^3/(\gcd(p^2,3)\log p)\). But the two differences \(u(p)-u(p^3)\), \(u(p)-u(p^2qr)\) have no rational ratio: the second carries nonzero \(q,r\) valuation coefficients. The proof is elementary: multiply a proposed rational relation among log primes by a common denominator and exponentiate; unique factorization makes all coefficients zero. The same argument applies to the two MRB gaps \(L_7=u_3-u_7,\ L_8=u_3-u_8\). Thus the one-endpoint phase limit in Section 1 is rank one because the second phase is suppressed, not because all three labels have a common clock.

## 3. What happens if the suppressed endpoint is given equal standing?

At \(r_m\) the positive interval beginning at the 8-endpoint \(v_8\), namely \([v_8,v_9]\), has its own simple maximum at its left endpoint. Its normalized mass is \(\exp(-\eta m+O(1))\) relative to the winning interval ending at \(v_7\), where
\[
\eta=(v_8+c)\!\left(s-\frac{\log(v_8/c)}{v_8+c}\right)
\approx0.02236087655>0.
\]
This is an endpoint rate comparison, not an arbitrary discarded term. If instead both left intervals are normalized separately at \(r_m\) and assigned masses \(1-\lambda,\lambda\) and the right interval receives mass 1, \(0<\lambda<1\), their limit after a nonzero exponential factor is
\[
G(w)=(1-\lambda)e^{-L_7w}+\lambda e^{-L_8w}-1.
\]
This is a controlled modification, not the original MRB derivative. More generally take any positive incommensurable \(L_1,L_2\), including two positive differences from the prime-shape family (order the labels as needed). In \(\Re w>0\) the convex combination of exponentials has modulus less than 1. On the imaginary axis it can equal 1 only if both phases are 1 (equality in the triangle inequality), which incommensurability allows only at zero. So activating an independent phase removes every exact nonzero imaginary tick. The same function still has zeros arbitrarily close to that axis from the left.

For the last assertion choose denominators \(k\to\infty\) with \(\theta_k=2\pi(kL_2/L_1-\ell_k)=O(1/k)\) by the pigeonhole/continued-fraction approximation. Near \(2\pi i k/L_1\), the implicit function theorem in \(\theta_k\) gives a zero with offset
\[
-\frac{i\lambda}{D}\theta_k
-\frac{\lambda(1-\lambda)L_1^2}{2D^3}\theta_k^2+O(\theta_k^3),\qquad
D=(1-\lambda)L_1+\lambda L_2.
\]
Indeed the derivative in the offset is \(-D\); plugging the first-order offset into the two quadratic exponential terms gives the negative real coefficient shown. The real part is strictly negative and of order \(\theta_k^2\); no positive-width zero-free strip on the left survives in this two-clock model. A useful distinction for the tournament and Collatz work is **no simultaneous exact return** versus **uniformly far from return**. The first can be a valuation theorem while the second fails. This construction is not a claim about GRH, Collatz convergence, or the total spectrum of the original MRB function.
