# Common divisor certificates in the two divisible-pair Erdős–Straus inventories

For the [dual tests](https://github.com/eliottcassidy2000/math/commit/015931bd47ba53ee17d6e781ca6d6596493af7aa), ask when the *same divisor* d works at one fixed h in both inventories. It must divide hp+1 and p+h, with d≡−1 mod 4h and d≡−p mod 4h. For h=1 this is the usual shared inventory. For every h>1 there is an exact dichotomy:

* If 4 does not divide h, no shared witness exists.
* If 4 divides h, the only possible shared witness is d=h²−1. It works for every prime p>h with
      p≡1 (mod 4h),   p≡−h (mod h²−1).
  In particular there are infinitely many such primes for each fixed h divisible by 4, by Dirichlet, since the two moduli are coprime and the prescribed residues are units.

Indeed d divides h(p+h)−(hp+1)=h²−1 and d≥4h−1. Its complement c=(h²−1)/d thus satisfies 1≤c<h, while reducing cd=h²−1 mod 4h gives c≡1−h² mod 4h. If h≡1,2,3 mod4 this residue has no representative in [1,h): its least positive representative is respectively 3h+1, 2h+1, h+1. If h≡0 mod4 it forces c=1, giving d=h²−1. Conversely the stated congruences make d divide both inventories and satisfy the required residue checks. As p>h, d≥1, the Type I quotient v=(p+h)/d<p and its t=(p+d)/(4h) cannot cause p∣ht (else p∣d, which is impossible from p≡−h mod d). The Type II t=(d+1)/(4h)=h/4<p and v=(hp+1)/d cannot be divisible by p. Thus both reconstructed decompositions have the correct p-divisibility classes.

For example h=4 and p=401 use d=15. The two primitive-parameter constructions give
    4/401 = 1/107 + 1/1604 + 1/171628
          = 1/104 + 1/2808 + 1/281502.
This classifies the shared witness at a prescribed h. It neither classifies independent witnesses at the same h nor proves every prime has a divisible-pair solution.
