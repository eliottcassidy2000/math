# No finite automorphism-type two-cycle can contain an abelian group

This adds a local obstruction to [the primewise analysis of nilpotent looping phases](https://github.com/eliottcassidy2000/math/blob/132e0d623cc95874aa2dd68f51a6858eecfd76f0/research/weil-automorphism-tower-nilpotent-loops-split-primewise.md). The underlying theorem is independent of the looping assumption:

**For a noncyclic finite abelian group A, both Aut(A) and Aut(Aut(A)) are nonabelian.** If a finite abstract automorphism-type loop has an abelian phase and is nontrivial, after each noncyclic abelian phase the next two phases are nonabelian. In particular its period is at least three. Any such loop has only 2-groups, by the independent primewise argument.

## Two shears and their adjoints

A has a primary component with two cyclic direct factors C_(p^e), C_(p^f), e≤f. On these factors take U to map the large generator to the small generator and to vanish on all others; let V send the small generator to p^(f−e) times the large generator, vanishing on the others. Then U²=V²=0. Hence X=1+U and Y=1+V are automorphisms, but they do not commute: UV and VU are supported on different factors, and VU is nonzero on the large generator. This proves P=Aut(A) is nonabelian.

Give A the symmetric perfect pairing obtained by putting the generator of each C_(p^j) in pairing with itself by 1/p^j in Q/Z and making all distinct direct factors orthogonal. The two endomorphisms U,V are adjoints. The operation

    δ(g)=(g^*)^(-1),    g in P,

is an involutive automorphism of P and sends X to Y^(-1). If δ centralized the inner automorphism induced by X, it would imply Y^(-1)X^(-1) belongs to Z(P). But that would imply X,Y commute, a contradiction. Thus two explicit automorphisms of P do not commute, proving Aut(P) is nonabelian.

If some two primary cyclic summands have distinct exponents, δ is even **outer** on P. The kernel of the action of P on the whole p-primary component modulo p is normal in P. X acts nontrivially on the quotient, while Y does not when f>e. Therefore δ cannot be conjugation in P, because it does not preserve that normal subgroup. In a hypothetical nontrivial loop with an abelian phase, Weil's distinct-exponent requirement guarantees precisely this case. In particular that phase's successor always has an explicit outer involution whose action on its inner subgroup is nontrivial.

For a cyclic phase the two-cycle exclusion uses a separate elementary argument: if Aut(A) is noncyclic then Aut²(A) cannot be abelian; if Aut(A) is cyclic, its order decreases again under Aut unless it is trivial. Thus no nontrivial 1- or 2-cycle has an abelian phase.

This concerns finite abstract isomorphism-type loops, not finite forward transients, and does not resolve the Collatz equivalence or exclude longer loops.
