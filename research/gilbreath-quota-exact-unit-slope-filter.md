# Exact unit-slope test for the marked quota rectangle below 2P

Keep the Q,e,P,a,d and literal offsets from the [sharp joint fence](https://github.com/eliottcassidy2000/math/blob/d02785e0fc4000dfd6738c76826fe13b2b422505/research/gilbreath-rectangular-quota-fence-sharp-joint-admissibility.md). Let p be odd prime, P<p<2P, and take a,d both units at p. Write l=p−P, E=eQ, and c=a/d mod p. The following is an exact test of admissibility, not just a bound on the slope.

First require the least signed representative of c to be ±h with 1≤h≤floor((l−1)/(e−1)); otherwise there is no hole. Form the ordinary integer interval J and one exceptional residue z:
```
c=+h: J=[1+(e−1)h,l],       z=l−1+eh mod p;
c=−h: J=[1,l−1−(e−1)h],     z=l−1−eh mod p.
```
There is a hole precisely when some x∈J, x≠z, satisfies

    least nonnegative residue of x/c modulo p > E.

An empty interval always rejects. The test costs at most |J| modular operations regardless of the size of the repeat word. It can be performed in O(log p) arithmetic steps by the floor-sum version below.

## Proof

In units of d the complement of the block-endpoint interval is I=[1,l]. The full repeated rectangle misses x precisely when x,x−c,…,x−(e−1)c all belong to I. Since l<p/2, consecutive differences of their representatives must be the same ordinary integer, and this is possible only for the stated ±h. The resulting intersection of shifts is [1+(e−1)h,l] on the positive sign and [1,l−(e−1)h] on the negative sign.

The partial initial row has points l+ic with 1≤i≤e−1. For positive c these are beyond l and strictly less than p, so remove none of the potential holes. For negative c only the lowest point belongs to the potential hole interval, at its right endpoint l−(e−1)h. This gives J. The exceptional pulse is at l−b/d, and b/d=1−ec, hence the stated z. Finally the trailing run consists of i c for 0≤i≤E, which hits x precisely when the least nonnegative residue of x/c is at most E. This proves both directions.

If E≥p−1 the tail fills the field, so assume E<p−1 and put B=E+1. Write u for the least nonnegative residue of 1/c. The count of surviving holes before excluding z is
```
sum_(x∈J) [ floor((u x+p−B)/p) − floor(u x/p) ].
```
Indeed each summand tests whether the least remainder of u x is at least B. Subtract one if z lies in J and passes the same test. Each floor sum is evaluable by the Euclidean algorithm: extract the integer parts of the slope and intercept first, then transpose the lattice points below the remaining line, swapping the modulus and reduced slope. This gives the logarithmic bound without enumeration of the eQ tail.

## First possible ±2 band: its endpoints are asymmetric

For l=2e−1 the positive candidate h=2 leaves exactly x=l in J. The negative candidate −2 leaves no x at all, because the partial initial row fills its sole rectangle hole. Further, l is odd, so p=P+l is even (P is odd); this formal band cannot occur at an odd prime. At the first possible odd modulus with larger slope, l=2e, the only candidates beyond ±1 are ±2 for e≥4. Now the negative slope leaves x=1, with pulse residue p−1, and its first trailing index is (p−1)/2. The positive slope leaves x=l−1 and x=l; these have trailing indices (p+l−1)/2 and l/2=e, respectively. For e≥4 the pulse z=4e−1 as an integer is outside J and below p, since P>2e. Thus
```
−2 works iff E<(p−1)/2;
+2 works iff E<(p+2e−1)/2.
```
Here l=2e and P odd make p odd as required. These are conditions on that local residue chart, not primality of any actual offset. They show exactly where the initial pulse and the long tail distinguish the two signs.
