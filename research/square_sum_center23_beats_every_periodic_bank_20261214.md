# Center 23: the actual integer graph beats every periodic palette

Let P_23(M) be the largest number of roots 1≤a≤M whose labels a²−23 are positive, different from 23, and have no square pair sums. Put D=4183/5390 and k=2L(1,χ_184)/(3ζ(2)), with χ_184 the quadratic character of discriminant 184. Then for each fixed 0<η<1,

    liminf P_23(M)/M ≥ D + [1−η − k∫_η^1 asinh(1/t)dt]/18.

For η=1/2 the right side is about 0.783790, strictly above D≈0.776067. By the [port-only reduction](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md), the induced r-arm subdivided star can have center 23 and maximum label at most (1.628+o(1))r². Optimizing η at 1/sinh(1/k) gives the upper coefficient ≈1.627344. The old coefficient from [optimal finite congruence palettes](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) is ≈1.660358. By [Euclid's periodic lifting theorem](https://github.com/eliottcassidy2000/math/blob/5cfe74ed7a315128e4f0c983a023a38f3218dee3/research/square_sum_center23_periodic_port_banks_local_global_20261214.md), this beats every periodic independent palette, not just every published congruence certificate. No optimality for integer banks is claimed.

## The unused marked fiber

In the attaining CRT construction, write x=(a²−1)/8 mod 4 for odd a. The exchanged dyadic pair x=0,2 has the following ternary rule: both sides get roots divisible by 3, and one side gets all roots with a²≡4 or 7 mod 9. Name the side that does not receive these roots x=2 (the opposite choice works just as well with x=0). Thus the set R of roots with a²≡17 mod 32 and a²≡4 or 7 mod 9 is unused and has density (1/8)(4/9)=1/18. Every a in R has v₃(a²−46)=1. Add all a in R∩(ηM,M] that have no neighbor anywhere in [1,M]. We count the bad roots from above by counting ordered incidences; that count is strictly below the supply. In fact the new roots are mutually compatible even before screening: within x=2 the dyadic square test fails.

## Hooley transfer at the physical divisor boundary

Fix one of the 16 classes a≡r mod q=288 in R. Any conflict with b>0 has both a,b odd (modulo 4 rules out even b), and z even, where z²=a²+b²−46. Write d=z−b, so for a in the top band

    d>0 odd,  d | (a²−46),  b=(a²−46−d²)/(2d).

Conversely, for odd a,d with d | a²−46, its paired divisor has the opposite residue mod 4 since their product is 3 mod 4. Thus the displayed b is an odd integer. Only 0<b≤M and b≠a need to be checked. For an upper incidence count, dropping the restriction b≠a causes no problem.

Write d=3^j n for j∈{0,1}. The congruence is equivalent to G_r(w)≡0 mod n, where a=qw+r and G_r(w)=((qw+r)²−46)/3. This polynomial is irreducible over Q because 46 is not square and is primitive: its leading and linear coefficients are supported for common-factor purposes on 2,3 and its constant term is coprime to 6. Its root-count function ρ(n) has no even or 3-divisible moduli, and at every other prime power is the root count of X²−46. The Dirichlet series for the unrestricted X²−46 root count is ζ(s)L(s,χ_184)/ζ(2s): at odd unramified primes the local factor is (1+u)/(1−u) when split and 1 when inert, and at 2 and 23 it is 1+u. Removing the factors at 2 and at the split prime 3 divides the residue by (3/2)·2=3. Hence

    ∑_{n≤Y}ρ(n) ~ κY,   κ=L(1,χ_184)/(3ζ(2)).

For example, this asymptotic follows by convolution: ∑_{n≤Y}(1*χ_184)(n)=L(1,χ_184)Y+O(√Y) by the hyperbola method and bounded character sums. The inverse local factors for 2 and 3 and the μ-on-squares convolution converge absolutely with weight 1/n; inserting them by truncation gives the stated main term.

[Hooley's equidistribution theorem for normalized roots of a fixed primitive irreducible polynomial](https://doi.org/10.1112/S0025579300003466) applies directly to G_r, over all moduli (no prime-modulus theorem is needed). Subtract two prefix asymptotics to see that the measures (1/M)∑_{n}∑_{w mod n:G_r(w)=0} δ_(n/M,w/n) converge on bounded rectangles to κ ds du, where 0≤u<1. For the j-th term, at scaled d/M=v=3^j s the admissible w/n form a bounded interval determined by

    η ≤ a/M ≤ 1,   0 ≤ ((a/M)²−v²)/(2v) ≤ 1.

There are only boundedly many integer translates of u to consider because v≥sqrt(1+η²)−1+o(1). The interval length is 3^j/(qv) times the length of the admissible a/M interval. The endpoints are piecewise continuous; the shifts r/M and 46/M² vanish uniformly away from a finite set of boundaries. Rectangle approximation justifies integration, with boundary sets of two-dimensional measure zero. In the measure κ ds du, changing s to v cancels the factor 3^j in the interval length. Therefore both j contribute equally, each with incidence rate κ/q times the integral of da'/v over the displayed admissible domain.

For fixed a'=t, change v to b'=b/M. Then v=√(t²+b'²)−b' and |dv|/v=db'/√(t²+b'²). Integration from b'=0 to 1 gives asinh(1/t). Summing j and the 16 classes counts at most

    [k M/18] ∫_η^1 asinh(1/t)dt + o(M)

ordered incidences with the first root in the added band. This gives the bound. The asymptotic is first-moment information, not a claim that the positive incidence counts are uniformly bounded or that the Ford–Qian balanced-divisor conjecture has been proved. The step here uses a marked residue class and a restricted physical window so the mean incidence per candidate drops below one.

For numerical verification use the primitive periodic character χ(n)=(2/n)(n/23)(−1)^((n−1)/2) on odd n not divisible by 23 (zero otherwise); summing to 10^6 with error at most 184/10^6 gives 1.5911<L(1,χ_184)<1.5916. The integral equals [t asinh(1/t)+asinh(t)]_η^1. At η=1/2, the code below recomputes a tiny exact divisor census; this is a sanity check, not the asymptotic proof.

```js
for (const M of [512,2048,8192,32768]) {
 let n=0,e=0,i=0;
 for (let a=Math.floor(M/2)+1; a<=M; a++) {
  if (a*a%32!==17 || ![4,7].includes(a*a%9)) continue;
  n++; const f=a*a-46; let hit=false;
  for (let d=Math.max(1,Math.floor(Math.sqrt(M*M+f)-M)); d*d<f; d++) {
   if (f%d) continue;
   const b=(f/d-d)/2;
   if (b>0 && b<=M && b!==a) {e++;hit=true;}
  }
  if (!hit) i++;
 }
 console.log(M,n,e,i);
}
// M     candidates, ordered edges, isolated
// 512       15    9   10
// 2048      58   51   32
// 8192     227  163  147
// 32768    911  645  587
```

There also exists one infinite independent set with upper asymptotic density at least the displayed lower bound. Each fixed root a has only finitely many neighbors, since they come from the finitely many divisors of a²−46 (which never vanishes). At stage j choose M_j arbitrarily large, retain an independent bank supplied above, and delete everything at most M_(j−1) and the finitely many neighbors of the retained earlier stages. Make these deletions o(M_j) and take the union. This conclusion concerns upper density, not natural density.

## Stronger: combine the incidence and large-prime screens

[The large-prime argument](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) already recovers at least half of every omitted fixed residue class. On either of the fixed windows [1,M/2] and (M/2,M] the same proof recovers at least half of its length in each residue class: replace M/q by the window length divided by q in the CRT main term, keep the same O(M) errors and prime cutoff, and note that the total logarithmic mass is twice that length divided by q times log M, up to O(M).

To improve this joint bound, inside R require gcd(a²−46,35)=1. Both 5 and 7 split; excluding their two root residues has costs 3/5 and 5/7, so the refined candidate set has density (1/18)(3/5)(5/7)=1/42. Use q=288·35 and the same argument for G_r. The omitted root factors at split primes 5 and 7 divide the mean by (5+1)/(5−1) and (7+1)/(7−1); their product is 2. The primitive check for G_r persists since its constant coefficient is now coprime to 2,3,5,7. Thus the mean incidence per candidate is halved on precisely these classes. Apply the incidence screen to the refined set on (M/2,M] and the large-prime screen on the other omitted roots. All the added roots from either screen are isolated in the entire physical window, so their union introduces no new edge.

Writing J=∫_(1/2)^1 asinh(1/t)dt, this gives
```
liminf P_23(M)/M ≥ (1+D)/2 + (1/4−kJ/2)/42
                 ≈ 0.8896883833.
```
In particular the resulting height bound is <(1.264+o(1))r² (coefficient about 1.2633514), improving the pure large-prime coefficient ≈1.268065. The note's first bound is the stand-alone incidence transfer; the combined bound is stronger. The infinite-upper-density construction also applies with the improved coefficient.

## Next test

Repeat the incidence integral for the omitted classes with v₃(a²−46)=2 by splitting the denominator into three possible powers of 3, and retain joint a/b residue labels rather than paying for all neighbors. A proof using that refined matrix could improve the bound; a bound on the number of degrees greater than zero at the full balanced scale remains a different analytic task.
