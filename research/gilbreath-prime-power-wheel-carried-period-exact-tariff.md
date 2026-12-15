# Prime-power wheel periods: the tradeoff between step length and number of returns

The [compressed terminal wheel lemma](https://github.com/eliottcassidy2000/each-problem/blob/38c15b758af23ceb09e3aa0e9f9bb9145d225e1a/gilbreath/terminal-wheel-compressed-period-obstruction.md) treats a squarefree wheel. Retain the ordinary prime powers in an odd modulus W>1, and let a repeated word of L nonzero increments have a marked return displacement δ mod W. The absolute state is carried between rounds. Put g=gcd(W,δ), d=W/g, and let K count complete rounds. Count their KL phase states, including the initial state but not the final endpoint; the walk itself must be legal at the endpoint too.

**Legality ceiling.** If K≥P−1, P the largest prime divisor of W, then rad(W)|δ. Indeed a nonzero displacement mod p produces zero among the p successive return addresses at phases 0,L,…,(p−1)L. This does not force δ=0 at prime powers. The threshold K=P−1 is sharp as a universal implication: take L=1, choose δ nonzero mod P but zero at every other prime, and choose the first state so the first return hitting zero mod P is the (P−1)st. Thus any K≤P−2 is possible without the radical condition.

**Exact coverage tariff once rad(W)|δ.** A legal K-round repeated word visits all unit states during those rounds iff it has enough available phases; the smallest block length over all such words is
```
L_min(K,δ) = φ(g) ceil(d/K).
```
In particular the minimum for arbitrarily many repeats is φ(g), not φ(W). The optimal complete phase cycle has L=φ(g), d rounds, Ld=φ(W) states, and reads each unit exactly once. In the opposite direction L·d<φ(W) is impossible even for infinite repetitions. These statements concern the designated repeat length and drift, not uniqueness of a shortest description of a step word.

## Proof and equality construction

A phase starting at x visits x,x+δ,…,x+(K−1)δ, all in one additive coset modulo g. Each reduced class mod g has exactly d lifts, all units since every prime of W divides g. There are φ(g) such classes. Per class one needs at least ceil(d/K) phase starts because any one contributes at most K distinct lifts. This proves the lower bound.

To attain it, list all reduced classes mod g in a fixed cyclic order, choosing one lift of each as its representative. Use the list once with its original representatives, then with each representative moved by Kδ, then 2Kδ, and so on through (ceil(d/K)−1)Kδ. In the Jth list each phase covers the next K consecutive positions of its δ-cycle. Jointly they cover every lift. Consecutive phases differ in their class mod g, including the last phase and the next-round start, since W is odd, g>1 and φ(g)≥2. Define the increments by subtracting consecutive phases and from the last to the next-round start at x₀+δ. They are all nonzero; every carried state stays a unit. At K=d one list suffices and has no repeats. For a differently specified terminal endpoint convention, the final endpoint would be one additional state in the initial phase class; the formula deliberately counts all phases of the complete rounds, not that extra state.

Example at W=27 and δ=3: g=3, d=9, so three rounds require six phases, whereas nine rounds require only two. The two-step period (1,2), beginning at 1 and advancing by 3 per block, visits all 18 units exactly once in its nine-round phase cycle.

## Scope on the actual prime tape

In prime-marker chunks of the cited wheel argument with enough compressed steps to force radical divisibility, a proposed repeat of length L must satisfy L≥φ(g) for its actual marked δ, provided the covered phase region contains the complete unit bank. Independently of the unknown δ this rules out L<φ(rad W). If δ has more prime-power divisibility, retain that extra precision in g; setting δ=0 recovers the squarefree bound φ(W). The exact finite-K tradeoff applies only if coverage is observed within K complete rounds. It does not bound arbitrary prime gaps, force a selected integer-valued Gilbreath route, or show abstract equality words occur in consecutive primes.

Connections used as inputs: [terminal Hall alphabets](https://github.com/eliottcassidy2000/each-problem/blob/e03872b419a23c5321d579d72fe605a27c046f5c/gilbreath/terminal-prime-band-hall-gap-alphabet.md) track actual phase coverage; the [Fermat-factor volume clock](https://github.com/eliottcassidy2000/math/blob/2652b3e99f40300a4a754eddd3b64e485cccf839/research/berggren-fermat-factor-volume-dyadic-clock-and-next-digit.md) shows what extra prime-power digits remember beyond the radical; [named matrix-comparison height](https://github.com/eliottcassidy2000/math/blob/525f11f41c30474592daa5a37ce8584f90857067/research/marked-global-frame-height-exact-volume-mixed-radix.md) is another case where the exact-volume bound admits an explicit list of labeled representatives.
