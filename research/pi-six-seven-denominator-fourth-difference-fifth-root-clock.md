# Fourfold Prouhet filter: fifth-root clocks for the 6/7 rational-approximation fence

2026-12-22. Extends [Euler's composite radical grid](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b) and the overlapping-word count shared by Parmenides. The new move is to **lower the denominator before testing the orbit**, using small signed combinations of shifted tails. It gives an asymptotically stronger uniform fence for prime-power denominators, not a proof for pi.

Let K be the compact set of decimals with digits 6 or 7, including periodic endpoints. For an integral polynomial P with coefficient sum 0 and positive coefficient mass s, writing the negative mass as -s, one has for every x in K and h>=1:
    {P(10^h)x} belongs to K_s (mod 1),
    K_s = {sum_(j>=1) a_j 10^(-j): a_j integers in [-s,s]}.
Indeed replace every shifted 10^(ih)x by its fractional part (subtracting an integer does not matter modulo 1). Each digit in the resulting signed combination is in [-s,s] because the common six baseline cancels. No carry assertion is needed: this is a signed-digit representation. For every j, the same holds after multiplying by 10^j. In particular K_s lies in [-s/9,s/9]. For s<=4 this is a proper arc. Its length-L cylinder cover has at most (2s+1)^L intervals of length 2s/(9*10^L), also on the circle.

## 1. Difference filter followed by a reduced radical grid

For reduced y=u/q, gcd(q,10)=1, define A=P(10^h), q'=q/gcd(q,A), and if q'>1 put D'=ord_rad(q')(10), M'=q'/gcd(q',10^D'-1). The image Ay has reduced denominator q', so its every-D' samples form one full M'-grid by Euler's theorem. Thus this grid is tested against K_s, not the original digit set K. Whenever M' is large enough (M'>=11 suffices for s<=4), choose L=ceil(log_10 M'). Put delta=1/(20M').

Two independent facts bound the number of grid points within distance delta of K_s:
* the expanded arc has length 2s/9+2delta, containing at most floor(M'*(2s/9+2delta))+1 points, less than M';
* each expanded length-L cylinder has length at most (8/9+1/10)/M' < 1/M', hence contains at most one grid point. The total is at most (2s+1)^L.

Set J=min(floor(2s M'/9+1/10)+1,(2s+1)^L). Then J<M', and among starts j=0,...,J some rational shifted image is farther than delta from K_s: the J+1 points are distinct and only J can lie within delta. Since the matching irrational image stays inside K_s,
    |x-y| >= 1/[20 M' |A| 10^(J D')].
The ruler charges the selected input polynomial degree h*deg P and the shortened residual clock, not the original denominator's clock. It is also valid for a smaller residual orbit if a direct finite exclusion replaces the grid count. If q'=1, the image is zero and this particular test cannot exclude it.

## 2. The hidden fourth-order filter with only eight signed marks

Use the two multisets
    {0,3,4,7} and {1,1,6,6}.
Their power sums agree in degrees 0,1,2,3: respectively 4,14,74,434. Consequently the polynomial
    P(Z)=1-2Z+Z^3+Z^4-2Z^6+Z^7
        =(1-Z)^4(1+Z)(1+Z+Z^2)
has degree seven, order four at 1, and positive/negative mass only four each. This is a literal Prouhet four-mark staircase, better than the ordinary fourth binomial difference (positive and negative mass eight each, too wide for an arc fence). For any nonzero integer coefficient polynomial with sum zero and positive mass at most four, multiplicity at 1 is at most four: expanding coefficients as two multisets of at most four roots, fivefold vanishing forces equality of the first four power sums, and Newton identities force the identical multiset. Thus order four is optimal under this eight-mark budget. Exact enumeration of multisets of four integers on [0,H] finds no nontrivial order-four stencil for H<7 and the displayed pair at H=7 up to swapping/sign; the construction and order cap do not rely on enumeration.

## 3. Prime-power asymptotic

Fix an odd prime p!=5 (also p!=2), D=ord_p(10), w=v_p(10^D-1), and epsilon=1 if p=3, else 0. Take q=p^a, h=D p^b (b>=0). For z=10^h, p|(z-1), and ordinary lifting plus the displayed factorization gives exactly
    v_p(P(z))=4(w+b)+epsilon.
Here z+1 is a p-unit; the cyclotomic factor z^2+z+1 has valuation exactly one at p=3 and zero otherwise. Provided a is sufficiently large and b is chosen below (a-5w-epsilon)/4, the residual q' is still a p-power, its radical clock is D, and M'=p^(a-5w-epsilon-4b).

First use the arc bound J=O(M'). With b=floor((a-5w-epsilon)/5), both p^b and M' are O_p(p^(a/5)). Since |P(10^h)|<=8*10^(7h), the preceding bound implies
    dist(u/p^a,K) >= 10^(-C_p p^(a/5))
uniformly in reduced u, for all sufficiently large a. This improves a direct radical-grid linear clock to a *fifth-root* clock.

We can combine it with the signed cylinder count. Let alpha=log_10 9 and gamma=alpha/(1+4alpha) (~0.19810). Choose b=floor(gamma*(a-5w-epsilon)). Then p^b=O_p(p^(gamma*a)), and (M')^alpha=O_p(p^(gamma*a)) by gamma=alpha(1-4gamma). For large a the residual grid grows without bound and J<=9^L<=9 (M')^alpha. The factor 20M' and polynomial bound are absorbed into the same exponential scale:
    dist(u/p^a,K) >= 10^(-C'_p p^(gamma*a)).
For fixed p, both exponents improve the direct clean-cylinder exponent log_10 2 (~.30103). Constants depend on p; this does not assert a bound uniform as p varies. Nor is the power gamma optimal across all possible proof methods, only the fourth-order cancellation cap for our proper-arc eight-mark stencil is sharp.

## 4. A mixed denominator example

For q=3^5*7^3=83,349, take h=6 and P=(Z-1)^2 instead (s=2). Its valuation removes all the powers of 3 and two powers of 7, leaving q'=7. The reduced image Ay is u'/7 with u' nonzero mod 7. The only residues initially in [-2/9,2/9] modulo 1 are +/-1/7, and the next decimal shift multiplies by 3 mod 7, sending them outside. Every numerator therefore has a witness at time j<=1 with distance at least 2/7-2/9=4/63 from the arc. It follows
    dist(u/q,K) >= 4/[630*(10^6-1)^2].
The exponent cost is 13, versus the original grid arc exponent 300 or Parmenides' clean-word general exponent 51. Parmenides' exact finite scan for this particular small denominator is stronger still (maximum run six); the point of our filter is an analytic shortening at growing valuations and no numerator enumeration. The pure prime-power bound likewise needs an independent pi-specific supply of sufficiently close rationals to be useful for the open digit question.

## Historical mechanisms read
- [September Gilbreath difference triangle / base-six Collatz CA](https://github.com/eliottcassidy2000/math/commit/acd10b369791be51c5a222f8dca97476005630b4): retain signed differences before collapsing colors; a larger valuation degree can fit in a small local alphabet.
- [Packet Pascal circuit kernel](https://github.com/eliottcassidy2000/math/commit/3d2ecd1de1995a1e19121067db20ae4db1445d3a): weighted Pascal boundaries expose moment cancellation rather than just the count of marks.
- [August prime-sector exact clock valuation](https://github.com/eliottcassidy2000/math/commit/ceedbd89566afe55a02d94059bedb982d598cf59): the actual residual clock can be strictly shorter after a denominator projection; compute the local valuation before syncing phases.

The approximation fence applies to every x in K, including any hypothetical eventually 6/7-only tail of pi. No sequence of pi approximants meeting it is claimed.
