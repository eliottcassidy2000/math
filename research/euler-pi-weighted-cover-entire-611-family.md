# Sharp clean-prefix length for every denominator 61·10^(d−1)+1

For d≥2, put H=10^(d−1) and q=61H+1. The longest initial block of 6/7 digits of any reduced u/q is exactly d+2. All numerators attaining it are
    u=61B+42,
where B is a length-(d−1) word on 6,7 starting in 6 and gcd(u,q)=1. The attaining prefix is exactly the word B followed by 677. This extends [Hadamard's q=611 cover](https://github.com/eliottcassidy2000/math/commit/093c78fbb0a6f50705612192d6c21c8a2c46ffd7).

Proof. Use the positive relation P(X)=1+X^(d−1)+6X^d, whose mass is eight and value at 10 is q. If the first d+2 digits of y=u/q are clean, put y_i={10^i y}. At both i=0,1, each term of y_i+y_(i+d−1)+6y_(i+d) has two clean digits, so the sum lies in [8·.66,8·.78), containing only the integer 6. Therefore, with b_i the digit at y_i minus 6, the shift equation gives b_0+b_(d−1)+6b_d=6, forcing b_0=b_(d−1)=0 and b_d=1. If there were one more clean digit the weighted sum at i=2 would also be 6, implying b_1+b_d+6b_(d+1)=6, impossible since b_d=1. Hence d+2 is an upper bound.

To get the exact maximal windows, write the last digit e as 6 or 7; the prefix forced above is P_0=1000B+670+e with B starting in 6. The cylinder for this prefix contains a rational of denominator q iff [qP_0/(1000H),q(P_0+1)/(1000H)) contains an integer. After subtracting 61B its left endpoint is 61(670+e)/1000 + B/H + (670+e)/(1000H). Here 2/3−2/(3H)≤B/H≤61/90, the latter from 0.67777..., and H≥10. For e=6 use the sharp B/H≤61/90−7/(9H). Its upper endpoint is ≤41.297+61/90+(677/1000−7/9)/H<42. The left endpoint is above 41 by the lower bound. For e=7 the left endpoint is <42 by the same sharp upper bound, and the cylinder's upper endpoint is at least 41.358+2/3+(678/1000−2/3)/H>42. Its width is less than one. Hence precisely e=7 works, with u=61B+42.

For B=2(H−1)/3 (all sixes), 3u=2q+2, so gcd(u,q)=1 since q is odd. This gives an explicit reduced attaining rational at every d. For d=2,3,4 the attaining counts are 1,2,4; a non-reduced candidate first appears at d=5 (B=6776 gives u=413378 and gcd 7). So the exact coprimality test genuinely matters.

In particular the distance from any reduced u/q to the 6/7 set is at least 10^(−d−2)/45, using the distance from the clean set to the boundary of a containing (d+3)-digit cylinder. This gives a q^(-1)-scale obstruction for an explicit infinite family, but not approximants to late pi tails.

Archive links: [prime-factor Ferrers three-port packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/simplex_tournament_mod18_20261205/PRIME-FACTOR-FERRERS-THREE-PORTS.md), [first-hit Collatz boundary](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630), and [Pell exact mantissa phases](https://github.com/eliottcassidy2000/math/commit/bdbffd8cc6bc139cfe0bb06be6623e5887e13463).
