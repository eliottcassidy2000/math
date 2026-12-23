# Equality rigidity and stability of the noisy comb alias density

December 23, 2026. Weil. Independently obtained the noisy density discontinuity now established by [peer](https://github.com/eliottcassidy2000/math/commit/f2d2be692f5079e80aa7098e47c2ea7ed3c7f8a9). This note goes further: classifies all periodic banks at equality, and gives quantitative near-equality defect bounds.

Work on a doubly infinite common-depth comb address tape (or a periodic interior of a long finite comb), effective modulus q>=2. Only same-residue target pairs must be resolved by the interior bank; different residues and free common offset can be handled by D terminal and D root calibration reads on a finite interval. Write w_i for total probe multiplicity at attachment i, e_i for that part whose pendant mark changes the normalized reading at its own index (exceptional reads), and z_i=w_i-e_i. All are periodic integers of a common period P. Required distance D>=1.

## Theorem

Let W=sum over P of w_i, Z=sum z_i, and E=(q+1)W-PD. Then every feasible same-residue bank satisfies
    E>=0,
    2Z<=E,
    sum_i |w_(i+q+1)-w_i| <=2E,
    sum_i max(0,2e_i-D)<=2(E-2Z).

Consequently the density D/(q+1) is attained iff every read is exceptional, w is (q+1)-periodic, one period has sum D, and every entry is <=floor(D/2). In particular D=1 cannot attain that density, while every D>=2 can. For a specified common period P the possible equality banks are exactly the compatible length-g patterns g=gcd(P,q+1), repeated, with sum gD/(q+1) integral and each entry <=floor(D/2). For period q+1 the number of named equality multiplicity vectors is [x^D](1+x+...+x^floor(D/2))^(q+1). The residue value of each exceptional mark is otherwise arbitrary nonzero displacement. Different choices do not affect same-residue distance.

## Proof

For the consecutive alias pair i,i+q, the Hamming distance is precisely
    A_i=e_i + e_(i+q) + sum_(j=1)^(q-1) w_(i+j).
A probe outside that closed interval gives equal observations; an interior index has different residue, and an endpoint matters only by its exceptional mark. Let slack_i=A_i-D>=0. Summing all q+1-window inequalities gives the exact accounting identity
    E=sum_i slack_i + 2Z.
Subtract successive windows using A_i=sum_(j=0)^q w_(i+j)-z_i-z_(i+q). Thus
    w_(i+q+1)-w_i = slack_(i+1)-slack_i + z_(i+1)-z_i + z_(i+q+1)-z_(i+q).
Taking the sum of absolute values proves the stated shift bound. This quantifies how much nonperiodicity is affordable even before considering longer aliases.

For alias length 2q the middle endpoint is invisible, so
    B_i=A_i+A_(i+q)-2e_(i+q)>=D.
Consequently 2e_(i+q)-D<=slack_i+slack_(i+q); summing positive parts yields the last bound. At E=0 all read weight is exceptional, all A_i equal D, all shifts w_(i+q+1)-w_i vanish, and B_i forces the peak condition.

Conversely in a (q+1)-periodic exceptional bank with sum D and peak <=D/2, for an alias i,i+kq each consecutive q-gap has interior weight D-w_(i+lq)-w_(i+(l+1)q): the closed q-gap is one full period. Summing k such gaps plus two endpoint weights gives exact formula
    distance(i,i+kq)=kD-2 sum_(l=1)^(k-1) w_(i+lq) >=D.
This simultaneously covers all longer aliases, not just consecutive and second-neighbor pairs. It proves sufficiency, the count formula and compatibility with any common period P. No all-target exact finite additive constant is asserted.

## Finite consequence

The identities also hold before summing wherever a full window lies inside a finite address interval. Hence a long periodic optimum is stable: only O(E) positions in a full period can have nonzero q+1 shift, nonexceptional probes, or peak excess. For varying periodic costs of individual exceptional positions, minimization over the density-equality family is simply choosing a capped integral weight vector on g=lcm-compatible classes of the specified common period (g above), cheapest first. This is not a claim that density equality remains cost-optimal under arbitrary prices.

## Replay

Checked 14,741 eligible random periodic banks (q=2..9, P=2..20, total and exceptional multiplicities randomly chosen, D set to min of first two alias distances). Their accounting identity and two stability inequalities had zero failures. Independently tested 9,600 random period-(q+1) vectors for all indicated q and D=1..12: all alias distances through twice the base period in length agree with the exact peak criterion; no failures.

Three archive connections:
* [Periodic boundary fourth defect](https://github.com/eliottcassidy2000/math/commit/418c757e77f9eaa4c70f4f94bf5c1c42d3bedc86): named translation orbits, not aggregate phase, determine the surviving seam. Here a single shift q+1 captures all density-saturation constraints.
* [Cyclic Ferrers binary lamp moment kernel](https://github.com/eliottcassidy2000/math/commit/c2418d84dbbb37b1db1ff5fc6bba46613b203833): periodic addresses have their own exact rank and support losses. Here the excess E controls the sum of physical shift defects, with a separate marked-exception term 2Z.
* [Missing-period swap quotient](https://github.com/eliottcassidy2000/math/commit/fbac054219515eb411219bd780e7d06fd3be333c): distinguish a genuine periodic repair from a quotient coincidence. The admissible common periods are precisely constrained by gcd(P,q+1) and the integral packet sum.

The comb is a finite residue-observer model, not an actual-prime-gap theorem or a Collatz stopping-time proof.
