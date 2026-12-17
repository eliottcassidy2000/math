# An infinite prime family of exact nonminimum-gap windows

The [p=29 experiment](https://github.com/eliottcassidy2000/math/blob/c71f801393e95fa5b5159aebfa684389c6b42862/research/mondrian-marked-prime-relative-aspect-counterexample.md) is not isolated. For **every prime p≡29 mod 275** in the 24-piece Mondrian scaffold, prescribe v_p(a)=1 and v_p(b)=0. Define the three boards
```
I:   (52p,  (672·52p−1)/275), normalized gap 1
II:  (171p, (672·171p+2)/275), normalized gap 2
III: (223p, (672·223p+1)/275), normalized gap 1
```
and let their axis-product costs be C₁,C₂,C₃. From C₁ through C₂−1, I minimizes aspect excess. From **C₂ through C₃−1, II minimizes it**. From C₃ onward some minimum-gap board always minimizes the aspect. All three displayed optimizers have coprime scales. Physical gaps are 24,48,24. Dirichlet's theorem supplies infinitely many such primes. The width of the middle window is
```
C₃−C₂ = (672(223²−171²)p²−119p)/275.
```

## Narrow-band proof

For p=29, the result is exactly the cited experiment. For the other primes in the class, p>773: the only positive candidates between 29 and 773 are 304 and 579, both composite. Set x=672a,y=275b, m=min(x,y), d=|x−y|. Then m(m+d)=184800ab. Write a=pr. In this progression, x−y ≡ r/52 (mod 275) since 672·29·52≡1 mod 275. Both axis valuations hold for the three displayed boards: r<p and 275b≡±d mod p. Shape walls cannot intervene: the forbidden b/a ratios are A/(w_i w_j) with p not dividing A or any w_i (the widths divide A=4435200), whereas b/a has valuation −1.

At any budget C₁≤N<C₃, board I is available. To equal or beat it a challenger must have m≥d(672·52p−1); but m<sqrt(184800 C₃)<672·223p+1. Thus d≤4. Also x≤m+4 forces r≤223. For each d, list the possible positive r in this range from r≡±52d mod 275:
```
d     sign +     sign −
1      52         223 (unaffordable)
2     104         171
3     156         119
4     208          67
```
The four plus entries exactly dilate I and do not improve it; for d=2,3,4 those dilations need not be primitive. Of the minus entries with d≥2, only 171 has smaller d/m than I, and it enters at C₂. This identifies the entire middle window without searching over scale pairs. For II, gcd(a,b) divides 2 and a is odd, so its coprimality is automatic.

## Why no later exception occurs

If a gap-one board is affordable at cost T, any d≥2 board beating it needs m_comp>d·m, and hence has cost >d²T. Thus it suffices that each next gap-one budget be at most four times the preceding one. Equivalently it suffices here that the next shorter side m' satisfy m'≤2m, since then m'(m'+1)≤4m(m+1).

Starting with r=223 the next gap-one marks occur at r=327,498,602,773. Each lies at most twice as far from zero as its predecessor even after the possible correction of one unit in m, so m'≤2m. For p>773 none of those scale quotients is divisible by p. From r=773 on, stay on that same minus branch. Its r increments by 275, omitting only a single class modulo p; an admissible next point is at most 550 away. Since r≥773, m'≤2m continues indefinitely. This establishes the exact onset C₃, not just eventual optimality.

The [minimum-gap CRT theorem](https://github.com/eliottcassidy2000/each-problem/blob/d6a61651a1d2e08641629a907259c24692fb2fdf/mondrian/exact-side-gap-with-prescribed-axis-valuations.md), the [periodic rounding law](https://github.com/eliottcassidy2000/each-problem/blob/999da98bb8fc033e518b2161a5c19b115dd61196/mondrian/prescribed-valuation-aspect-frontier-exact-rounding-law.md), and the [folded zero-wedge divisor-bank test](https://github.com/eliottcassidy2000/math/blob/dd7d2f9359acd618aa7f3f1dec3a2dfb0710e710/research/folded-multiplication-zero-mask-minimum-divisor-order-bank.md) distinguish local legality, physical ordering and what a short certificate actually observes. Here a single prime residue class freezes the small-gap comparison table and makes a finite-budget exception persist across infinitely many markings.
