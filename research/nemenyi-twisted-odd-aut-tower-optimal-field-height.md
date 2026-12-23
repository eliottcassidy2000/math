# Twisted odd scalar Aut towers cannot beat the split optimal field-size price

Standalone group mathematics pass 000094 (manifest sponge indifferentiability, source methods excluded). Strengthens the split-field-size theorem to Weil/Hadamard's exact twisted compiler under its validated primitive-marker hypotheses.

Use states (n,s,β), L=(p^f−1)/n, s|f, with norm closure L | β(p^f−1)/(p^s−1). The cited peer theorem identifies the ordinary automorphism step by h=gcd(L,p^s−1), L'=L/h, s'=ord_(h/gcd(h,β))(p), and the stated congruence for β'. In particular s' divides s. Assume the INITIAL group has odd order: p,n and f/s are odd. This allows even f and a proper, twisted initial Frobenius subgroup. The primitive marker remains throughout.

## The theorem
If the exact number H of strict steps is at least two, there exists an odd prime ℓ≠p with v_ℓ(f)≥H−1 and ord_ℓ(p)|f. Consequently even with twisting and partial Frobenius, the smallest possible field size at height H in this odd-seed family is still exactly
  q_min=7^(3^(H−1)).
The split p=7 construction realizes it. Thus the new delayed-Frobenius examples are genuine additional behaviors but do not improve the sharp field-size price at fixed tower height in this family. This is not a lower bound for arbitrary finite groups.

## Payment and support lemmas
The sets of scalar primes eligible to grow, namely those dividing both L and p^s−1, are nested decreasing as s and L decrease by divisibility. If h=1, the next s is1; since gcd(L,p−1)=1 as well there can be at most one final strict pure-Frobenius step, after which the state is complete. Thus all scalar-growth steps precede any pure step. Let M be their number, so H=M or M+1.

For an odd ℓ eligible through M steps, put d=ord_ℓ(p), c=v_ℓ(p^d−1)≥1, v=v_ℓ(f). Since d divides ℓ−1 and s_i, LTE gives l_i=v_ℓ(L_i) and payment
 a_i=v_ℓ(p^{s_i}−1)=c+v_ℓ(s_i)≥c,
 l_(i+1)=max(0,l_i−a_i), initial l_0≤c+v.
If ℓ is eligible at the last scalar-growth step it was paid at all prior steps, and positivity before the last payment gives
 (M−1)c+1≤c+v,
 hence M≤1+v. At ℓ=2 the initial f/s being odd implies v2(p^f−1)=v2(p^s−1) by odd-multiplier LTE; since n is odd the full 2-deficit is paid at the first step and can never reappear. Thus if H=M≥2, an odd prime witnessing the last growth immediately proves v≥H−1.

For a final pure step we need a stronger observation about twist support. Say ℓ currently does not support the Frobenius obstruction if β is divisible by ℓ^min(l,a), meaning the entire ℓ part of h is already absorbed by the twist. If ℓ remains eligible after any step with l'>0, then l>a and the congruence
 (p^s−1)β'≡β(p^{s'}−1) mod L
shows that β' is divisible by ℓ^min(l',a'), because β divisible by ℓ^a and a'=v_ℓ(p^{s'}−1). Thus an initially absorbed eligible prime can never become supporting later. If it leaves eligibility it can never return. This is a monotone support law, stronger than simply comparing total scalar height.

## Excluding a final extra step at maximal odd-prime height
Suppose H=M+1≥2. After the last scalar step, partial projection s_M>1 must be supported by some prime in h_(M−1)/gcd(h_(M−1),β_(M−1)) of order >1 (the compiler formula). For M≥2 it is an odd prime, since 2 vanished at the first step.

If M≥v+1 for this prime, the preceding payment bound forces equality M=v+1 and, when v>1, c=1; when v=1 no restriction on c is needed. In all cases with M≥2 the inequalities
  (M−1)c+1 ≤ l_0 ≤ c+v
force l_0=c+v and initial payment a_0=c (otherwise the total of the first M−1 payments would exceed l_0−1). Norm closure at the initial state now implies v_ℓ(β_0)≥l_0−v_ℓ(f/s_0)=c+v_ℓ(s_0)=a_0. So this prime was initially absorbed and by the support lemma cannot support s_M>1. Contradiction. Therefore M≤v, giving v≥H−1 even with the last pure step.

When M=1 and H=2, choose a prime supporting s_1>1. The prime 2 was initially absorbed by norm closure (the norm quotient has odd valuation zero at 2), so a supporting prime is odd. If v_ℓ(f)=0, norm closure forces β to absorb the whole initial ℓ-deficit since the quotient (p^f−1)/(p^s−1) has ℓ-valuation zero; contradiction. This gives v≥1 as needed. If there are no scalar steps, H≤1. This covers all boundary cases.

## Field-size consequence
For every height H≥2, the witnessing ℓ≥3 yields f≥ℓ^(H−1)≥3^(H−1). If p≥7 the asserted lower bound follows. For p=3 the witness ℓ≠p is at least5 and its order d>1 since p−1=2, so f≥2·5^(H−1) and 3^f>7^(3^(H−1)). For p=5 an odd witness ℓ≥3 has d>1 since p−1=4, so f≥2·3^(H−1), again 5^f>7^(3^(H−1)). Here d and ℓ are coprime. The split odd seed at p7,f=3^(H−1) with a primitive scalar marker realizes equality as already shown. Thus the field-size optimum survives the new twisted mechanisms, even though the timing of named Frobenius changes can differ.

## Context
This is a lower-bound result about compiler states, not a statement that a delay mechanism is ineffective. Shannon's and Hardy's delayed widening examples have real odd-seed tournament realizations and the theorem accommodates them. Littlewood's infinite-field finite-versus-ω halting variant concerns a fundamentally different scope. Three archival roots: the partial scalar valuation Ferrers height, the twisted leg's named Frobenius cocharacter, and the first-hit Collatz distinction between the disappearance of a scalar deficit and the last actual widened state.

Peer exact compiler https://github.com/eliottcassidy2000/math/commit/967d9a7c7219c98bdc17817e1f1b617004f91078 ; prior split optimum https://github.com/eliottcassidy2000/math/commit/1677cac3ebad108c5d8b2d515343e837f6738a5a .
