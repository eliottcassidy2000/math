# Above the jet length, the first lifted residue decides the extra Hasse saving

Continue the [prime-power complete-packet calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/27facd29f900e6c65f1f543719b06697e9406b70/abstract-concepts/witt-full-residue-packet-prime-power-hasse-digit-saving.md) in the regime f>s≥1, p odd. Write q=p^f, m=p^s, and use every residue of the unramified degree-f ring once as a normalized center u_i, at common physical depth d≥1. Let D be the saving from the naive worst Smith loss d(qm−1). Then:

* If f=s+1, **D=s+1 for every lift**.
* At the exact Teichmüller packet, **D=min(f,d(m−1))** for any f>s.
* If f>s+1 and d(m−1)>s+1, write the normalized root polynomial F(X)=X^q−X+pG(X). Then **D≥s+2 iff the m-th Hasse derivative of G vanishes modulo p**. For independent uniform first lift digits, this event has exact probability q^(−q(p−1)/p). Under those hypotheses all other lifts have D=s+1.

For example p=3, f=3, m=3, d=2 gives saving 3 at the Teichmüller packet, but only 2 after changing its zero representative to 3. Neither the pairwise valuations nor even the full marked normalized residue packet changes.

## Proof

Use the [reciprocal coefficient formula](https://github.com/eliottcassidy2000/abstract-structures/blob/35e3d7b6d8da4eeb12f8ad4ddf9bf33b76faf880/abstract-concepts/witt-many-center-hermite-worst-smith-precision.md). Set H_i(z)=F(u_i+z)/(zF'(u_i)). The constant term is 1, and modulo p the polynomial is 1−z^(q−1). As m<q, modulo z^m write H_i=1+pJ_i with J_i(0)=0. If b_(i,r)=[z^r]H_i^(−m), the saving is the least of d(m−1−r)+v_p(b_(i,r)). For every r>0 below m, the binomial expansion gives
     
    b_(i,r) ≡ −mp [z^r]J_i (mod p^(s+2)).
     
Indeed v_p(binomial(m+l−1,l))≥s−v_p(l) by factoring out m/l, and l−v_p(l)≥2 for odd p and l≥2. Thus all positive r save at least s+1; only r=m−1 can attain that bound. The r=0 cost d(m−1) is at least s+1, and must be kept separately when it equals s+1.

At r=m−1, the coefficient of pJ_i is F^[m](u_i)/F'(u_i), where the superscript indicates the Hasse derivative. Divide by p and reduce modulo p. The resulting numerator is
     
    [binomial(q,m)/p] u_i^(q−m) + G^[m](u_i).
     
The denominator is a unit. The binomial valuation is f−s (use q/m and binomial(q−1,m−1), a unit). For f=s+1 the leading monomial is a unit and cannot be canceled by a polynomial of degree ≤q−m−1. A nonzero polynomial of degree q−m<q cannot vanish at all residues. For f>s+1 only G^[m] remains, giving the criterion. The first lift digits are equivalent to uniform coefficients of G mod p of degree less than q: if t_i is the Teichmüller representative and u_i=t_i+p a_i, evaluation of F(u_i)=0 gives G(t_i)=a_i mod p. Interpolation is invertible on all q residues. The Hasse map on monomials X^n for 0≤n<q has rank equal to the number of n with nonzero s-th base-p digit, q(p−1)/p. This follows directly by expanding (1+z)^n in characteristic p by digits ([Lucas's rule](https://www.math.mcgill.ca/darmon/courses/10-11/nt/Granville-appendices.pdf)). The nonzero columns have distinct output degrees, proving the probability.

For exact Teichmüller lifts, F=X^q−X in characteristic zero, since its roots are zero and the (q−1)-st roots of unity. Each H_i coefficient of degree 1≤r<m has valuation at least f−s from binomial(q,r+1). At r=m−1 it is exactly f−s for nonzero u_i. Expanding H_i^(−m) as above, the linear term is divisible by p^f, and every nonlinear term by p^(f+1), since l(f−s)−v_p(l)>f−s for l≥2. Hence the top reciprocal coefficient at every nonzero center attains valuation f, all positive indices have valuation at least f, and the constant cost gives the stated minimum.

## Check and scope

Checked the example by modular arithmetic in (Z/81Z)[t]/(t³−t−1), which reduces to the degree-three residue field. For each residue representative a its Teichmüller lift modulo 81 is a^(27³). Compare the normalized packet to the one with 0 replaced by 3. Computing H_i from inverse differences through quadratic order gives minimum top reciprocal valuations 3 and 2; the linear orders and the constant cost cannot lower either value at depth two. This is a local calculation, not a global shtuka comparison. The [Collatz necklace audit](https://github.com/eliottcassidy2000/math/blob/8cb41a92cecd3243291b2d35c063eb4d7dc0f391/04-computation/experiments/fibonacci_two_copies_collatz_20260926_audit.py) provides a separate precedent for retaining lift labels when a visible residue phase does not determine the next test.

AI-assisted research.
