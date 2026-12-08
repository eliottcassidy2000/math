# Fermat primality versus tournament realizability: an exact first split

The sixth Fermat number F5 is already composite. The open question is whether a sixth *Fermat prime* occurs later. This is not equivalent to the Chan–Pak spectrum conjecture. The precise bridge is **factorization of the count versus factorization of a witness**.

## Three operations, not one

1. A single backward seam produces every Fermat number Fk = 1+2^(2^k), whether prime or composite. Set m=2^k, take the forward tournament on 0,...,m+1, and reverse only (0,m+1). The straight path and all choices of a subset of the m interior vertices before the backward arc give the count. The tournament is strong (it has a spanning directed cycle). Witness existence therefore cannot test primality on this family.
2. Every tournament has linearly ordered strong components. A Hamilton path concatenates one path in each (and cannot return), so its count is the product. A nonsingleton strong component has at least three paths by [Busch](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Volume_13/PDF/v13i1n3.pdf), so a prime H forces exactly one nonsingleton component. Conversely a factorization into realized nonunit counts yields an ordered-join witness with at least two nonsingleton components.
3. A prime dividing an existing count is not thereby itself a count. The exact failure in miniature is 63: both possible nonunit splits 7·9 and 3·21 require a forbidden count, despite 63 itself occurring. Therefore all its realizers have one nonsingleton component. This is the opposite behavior from the sixth Fermat number below.

This reframes the earlier [Fermat line and Pépín clocks](https://github.com/eliottcassidy2000/math/commit/96cddfc8964f8c6989893e1309da620edd4a91ab), [Busch rigidity](https://github.com/eliottcassidy2000/math/commit/f941088d7f9c9e076c63cf35450c69227dbdb92c), and [prime-role atlas](https://github.com/eliottcassidy2000/math/blob/9590a4da45a032f621b2f34e1d31bbb04951929d/05-knowledge/results/prime_roles_tournament_symmetry_atlas_20261208/README.md). Rigidity forbids relabeling symmetry, not a splitting of the count into components.

## The first arithmetic split really lifts to a tournament

[Euler's factorization](https://maths-people.anu.edu.au/~brent/pd/factoring_2010.pdf#page=25) is F5 = 641·6,700,417. Here are explicit separate strong cores:

- **641, eight vertices:** outgoing row masks (100,77,152,81,99,142,164,27), bit j means the arc points to j. Count by enumerating vertex words.
- **6,700,417, 25 vertices:** the ascending transitive spine 0,...,23 plus one apex that beats {0,3,4,7,8,11,12,15,16,18,20,22}. For apex in the middle write i for the last vertex of the increasing prefix and j for the first of the increasing suffix. If i loses to the apex and the apex beats j, the contribution is 2^(i−j−1) for i>j, one for j=i+1, and zero otherwise. The two empty-side cases contribute one apiece. The total breaks down as 6,700,408 + 7 + 2. The replay checks reachability as well as the counts and factor primality.

The ordered join has **33 vertices**; the canonical single-backward-seam witness has **34**. No minimality claim. Add a singleton in front of the split witness to obtain two inequivalent realizers of the same count **and order**: one has one nonsingleton strong component, the other has two. At F0 through F4 the counts are prime and the latter behavior is impossible. On both prime factors of F5 the doubling clock has order 64 and reaches −1 after 32 ticks. In fact this clock agrees on **every nonunit divisor of any Fk**: 2^(2^k) = −1 there, and all proper divisors of the candidate order 2^(k+1) divide 2^k. Thus the clock can be completely uninformative about whether the witnessed total splits.

## The exact conditional statement

For any Fermat number, the following implication is unconditional: a split witness implies compositeness. A *complete* split into prime-count strong components exists if and only if each prime divisor of that Fermat number is realized (repeat its core with its ordinary multiplicity). This is a restricted form of Chan–Pak, not a consequence of the Fermat seam. Neither forbidden value divides any Fk, since 2 has order 3 modulo 7 and can never reach −1. Thus **under Chan–Pak, Fk is prime if and only if every witness has exactly one nonsingleton strong component**. Under the same hypothesis, the statement “there is no sixth Fermat prime” becomes “for every k≥5, there exists at least one split witness for Fk.” Note the quantifiers: there still always exists an unsplit witness.

Run `node replay.js` for the explicit receipts.
