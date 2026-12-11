# Cylinder certificates permit positive smoothing in Erdős #25

**PROVED, restricted random-phase block model. The unrestricted deterministic problem remains OPEN.** A union mask can genuinely concentrate its Fourier energy, as in [Riemann's many-branch example](riemann_erdos25_boolean_union_can_saturate_many_branch_leverage_20261211.md). Rather than asking the mask to spread itself, one can construct a positive smooth majorant. The charge depends on one witnessing cylinder at a time, not on the number of primes read by the entire union.

## Certificate bound

Use the setting and marked residue trees of [the previous block estimate](erdos25_residue_tree_spectral_leverage_erdos_20261211.md). Thus a finite block has smallest modulus \(D\), period \(P\), full-mask indicator \(f\), Haar mean \(b\), and exact-conductor Fourier energy \(E_d\). Its tree has leverage \(L_{p,k}\) at conductor \(p^k\), giving
\[
 |\widehat f(\chi)|^2\le E_d\prod_{p^k\Vert d} L_{p,k}
 \quad(\chi\text{ of exact conductor }d).
\]
Write
\[
 R_{p,k}=\max(1,\max_{1\le i\le k}p^i L_{p,i}),\qquad
 C=\max_{q\ {\rm in\ block}}\prod_{p^k\Vert q} R_{p,k}^{1/2}.
\]
Then under a uniform phase, the expected largest normalized prefix count with the legitimate starts \(n\ge q\) is at most
\[
 C\left(2b+\sqrt{8b(1-b)/D}\right).
\]
Late starts are allowed too. Summability of these bounds across blocks gives a.s. natural density equal to the realized full profinite mass, with arbitrary dependence between the uniform phases. In particular, high weighted degree in the Fourier expansion of the OR does not by itself obstruct this criterion.

**Proof.** In each prime-power coordinate \(p^a\Vert P\), keep a random number of initial least-significant digits \(J\in[0,a]\), with \(\Pr(J\ge k)=R_{p,k}^{-1/2}\), and redraw the other digits uniformly. These tail probabilities are nonincreasing. Use independent redraws across the coordinates to define the averaging operator \(T\). Its multiplier on exact conductor \(p^k\) is \(R_{p,k}^{-1/2}\): a character of that conductor survives prefix conditioning exactly if at least \(k\) digits are kept.

If \(f(x)=1\), pick one original cylinder \(q\) witnessing it. That cylinder is preserved whenever each coordinate retains its \(v_p(q)\) required digits. The probability is at least \(1/C\), regardless of how many other cylinders overlap or how they disagree. Thus \(f\le C Tf\) pointwise. The mean of \(h=Tf\) is still \(b\). In the primitive conductor-\(d\) coefficient bound, the squared multiplier \(\prod_{p^k\Vert d}R_{p,k}^{-1}\) cancels the leverage cost \(\prod_{p^k\Vert d}p^k L_{p,k}\). In particular every coefficient there has squared magnitude at most \(E_d/d\).

Parseval in the phase and \(\sum_{u=1}^{d-1}|N^{-1}\sum_{n\le N}e^{2\pi iun/d}|^2\le d/N\) now give variance for the average of \(h\) at most \(b(1-b)/N\). Since no modulus acts below \(D\), round larger prefix lengths up to \(2^jD\); the actual count is monotone and its average is at most twice the up-rounded average of \(C h\). Bound the supremum of the centered averages by the square root of the sum of their squares and use the geometric series \(\sum_j(2^jD)^{-1}=2/D\). This proves the claimed expected maximum. Summability and Tonelli control the omitted delayed blocks uniformly in the prefix length, and for each finite subunion its eventual density agrees with its full periodic density. Haar continuity identifies the limit.

**Two refinements.** A local depth-\(k\) mark actually survives with probability \(\mathbb E[p^{-(k-J)_+}]\), so \(C\) can be replaced by the maximum reciprocal product of these exact probabilities. Also one may smooth only the activated full submask \(f_j\) of \(q\le2^jD\), using its own tree. At the \(j\)-th rounded endpoint, the delayed count is bounded by the corresponding full-submask count. The proof yields the bound
\[
 2\sup_j C_j b_j+
 2\left(\sum_j\frac{C_j^2 b_j(1-b_j)}{2^jD}\right)^{1/2}.
\]
This alternative uses the activation distinction in [Hadamard's missing-prime result](hadamard_erdos25_activation_exponent_missing_prime_20261211.md), but no omission-system hypothesis. It does not by itself control the certificate cost for an arbitrary block.

## A strict separation from both preceding sufficient tests

Let \(r=2^L\), use tags \(t\in\{3,5,7\}\), and choose a finite fresh alphabet of primes \(p_i\ge13\). The block contains \(rtp_i\) for every \(t,i\), with residue conditions
\[
 n\equiv0\bmod r,\quad n\equiv0\bmod t,\quad
 n\equiv a_t\bmod p_i,\qquad (a_3,a_5,a_7)=(0,1,2).
\]
Pick the smallest \(p_i\) first, then use as many fresh larger primes as required; different blocks get disjoint alphabets. Each certificate reads only one of the three tags and one of the many three-label coordinates, besides the common gate. The gate costs \(R_{2,L}=2\), each tag costs at most \(3/2\), and each three-label coordinate costs at most \(3p_i/(p_i-3)<4\). Thus \(C\le\sqrt{12}\), uniformly in the alphabet. On the slice where the gate and all three tags pass, the union over \(i\) has density \(1-\prod_i(1-3/p_i)\). Ensure this is at least \(1/2\). Hence \(1/(210r)\le b\le1/r\) and \(Db\ge p_{\min}/70\), so our new expected bound is \(O(b)\).

For the previous unsmoothed quantity \(B_{\rm tree}\), write its weighted squared norm including the constant as \(B_{\rm tree}+b^2\). On each tag and gate coordinate, dropping its nonconstant weights to 1 can only lower this norm (all represented nonzero conductors there have weight at least 1). Parseval on those coordinates is now averaging squared weighted norms of slices. On the slice with the gate and all tags active, of measure \(1/(105r)\), the mask is \(1-\prod_i g_i\), with \(g_i=1_{\{x_i\notin\{0,1,2\}\}}\). Write \(\mu_i=3/p_i\), \(\kappa_i=p_i L_{p_i,1}\ge3\), the latter by the mean leverage formula. The squared weighted norm of \(\prod_i g_i\) is exactly
\[
 \prod_i((1-\mu_i)^2+\kappa_i\mu_i(1-\mu_i))
 \ \ge\ \prod_i(1+\mu_i/2).
\]
The weighted norm squared of \(1-\prod_i g_i\) is this product with the exact factors, plus \(1-2\prod_i(1-\mu_i)\), hence at least \(\prod_i(1+\mu_i/2)-1\). The divergence of the reciprocal prime sum makes this product arbitrarily large while \(D=3rp_{\min}\) stays fixed. We can in particular force \(B_{\rm tree}/D\ge1\) in every block. This is failure of the earlier **certificate**, not a claim that the actual unsmoothed delayed averages are large.

Use \(\lceil 2^L/L^2\rceil\) such blocks per level \(L\ge2\). Then \(\sum b\) converges and \(\sum b\log(1/b)\) diverges, and \(\sum\sqrt{B_{\rm tree}/D}\) diverges by construction. The new bound nevertheless is summable. Moduli are distinct (the fresh large prime and the tag identify the block member, and the power of two identifies the level). Arbitrary uniform-phase couplings are allowed even though the blocks share the small tag and gate primes.

## Finite replay of the certificate inequality

For the CRT coordinates \(2,3,5\), retain each full coordinate with probability \(1/2\). Exhaust all residue templates with optional moduli \(6,10,15\). Each check uses the exact certificate survival probability, including accidental success on redraw. The redraw kernel is integer-scaled by \(8\cdot30\).

~~~python
from itertools import product
from math import prod
P, primes, moduli = 30, (2,3,5), (6,10,15)
W = [[prod((p+1 if x%p==y%p else 1) for p in primes)
      for y in range(P)] for x in range(P)]
masks = checks = 0
for r in product(*(range(-1,q) for q in moduli)):
    f = [int(any(x%q==a for q,a in zip(moduli,r))) for x in range(P)]
    h = [sum(w*v for w,v in zip(row,f)) for row in W]
    assert sum(h)==8*P*sum(f)
    for x in range(P):
        for q,a in zip(moduli,r):
            if x%q==a:
                m = prod(p+1 for p in primes if q%p==0)
                assert h[x]*(4*q) >= m*(8*P)
                checks += 1
    masks += 1
assert (masks,checks)==(1232,10950)
~~~

**Next bottleneck.** A deterministic solution still needs to bound the actual phases or change the exposure argument. Even in the random-phase setting the worst certificate could have many expensive marked coordinates. The pointwise proof permits choosing the cheapest witnessing cylinder at each point; a usable positive envelope with a cost depending on the distribution of these minima, rather than their worst value or a globally priced cover, would extend the result.
