# The zero-skew Pollock geometry separates prime-power exponents mod 3

The [archived Clebsch calculation](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-clebsch-skew-divisor-window-and-sharp-prime-cutoff.md) rules out all prime targets above 421 in the entire centered zero-skew surface. It includes the off-line directions as well as the [fifteen rational lines and their Petersen incidence](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/petersen-Dolgachev.pdf). Here is a further rigidity law, for prime powers, plus a positive Pell family at the surviving cube scale.

Write F(x)=(x³−x)/6. Use five integer shifted indices x_i≥1, target N, and vanishing centered third moment. The average m is an integer (the same mod-5 argument as in the archived calculation); put w_i=x_i−m, Q=Σw_i². Then

    6N = m[5(m²−1)+3Q],      0≤Q≤4(m−1)²,

where the upper bound uses both positivity and the zero third moment. Indeed normalize the negative magnitudes by m−1 (m=1 is trivial). Their total s is at most 2, either because there are at most two negatives bounded by one, or because there are at most two positives and their cube sum is at least s³/4, whereas the negative cube sum is at most s. The negative squares sum to at most s, and the positive squares sum to at most sqrt(s·s)=s by Cauchy. This yields the bound. In particular m≥2 when N>0 and

    (5/8)m³ ≤ N < (17/6)m³.

Let N=P^a with P>3 prime. Since m divides 6P^a, write m=dP^b, d∈{1,2,3,6}. If 3b>a, the lower bound rules this out because (5/8)·P>1. If 3b<a, the upper bound requires P^(a−3b)<612. Therefore:
- for a≡1 mod 3, no zero-skew lift when P≥613;
- for a≡2 mod 3, no zero-skew lift when P≥29;
- for a≡0 mod 3 and P≥11, necessarily b=a/3 since otherwise P³<612, then d=1 since (5/8)d³≤1. No claim on the two smaller primes is needed here.

At the centered scale m=P^(a/3), the exact target equation becomes Q=(m²+5)/3. On a Petersen paired line, w=(u,−u,v,−v,0), so the surviving norm problem is u²+v²=(m²+5)/6 with |u|,|v|≤m−1.

This scale is not empty. Taking v=0 gives the Pell equation m²−6u²=−5. Start at (m,u)=(7,3) and multiply m+u√6 by each power of 5+2√6. This preserves the equation, gives infinitely many distinct m with m−u≥2, and yields five strictly positive tetrahedral summands at shifted indices (m−u,m,m,m,m+u) for every resulting target m³. For m=7, the target 343 is 10+56+56+56+165. This produces cube targets, not necessarily prime cubes.

The conclusion is a limitation of *using the entire zero-skew geometry* as the proof mechanism, not a limitation on Pollock representations. For the excluded prime-power families any successful positive proof must force a nonzero centered cubic moment, regardless of which retained symmetry or line is used.
