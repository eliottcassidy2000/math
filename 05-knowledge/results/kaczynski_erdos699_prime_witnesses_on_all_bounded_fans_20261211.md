# Actual common primes on every bounded-surcharge #699 fan

The near-extremal address classification can be turned into a prime witness theorem. Fix a surcharge cap C, and take the target address multiplicity m+2 with m sufficiently large in terms of C. For every sufficiently large actual row in that classified bounded-surcharge family, at its marked column j, every
```
2 <= i <= c_(m,C) (log_2 n)(log_3 n)/(log_4 n),     i<j,
```
has a common prime divisor of binom(n,i) and binom(n,j), and that prime exceeds the displayed cutoff. Here log_k denotes k-fold iterated logarithm. The constant and the threshold for the marked-fan criterion can be taken effective once the bounded endpoint parameters are supplied. This certifies the geometric fan columns, not arbitrary columns or Erdős #699 in general.

## Two routes out of the fan

Reflect j to n-j if needed. A marked horizontal fan has
```
n=qK,   K=2m q+r,   j=hK-2,    h z+1=cq
```
with r,z,c bounded in terms of C, z nonzero. The integer c may be zero. Thus
```
z j = c n-K-2z,
2m(n-1)=K²-rK-2m.
```
Let p be a prime greater than i, 2, |z|, and the other bounded constants below. If p divides K, then p divides n and j=-2 modulo p, giving first-digit carries in both binomials.

If p divides n-1, its first n-digit is 1. A failed first-digit carry for j would require j=b modulo p with b=0 or 1. Then the first identity gives K=c-2z-zb modulo p, and the second forces p to divide
```
R_b=(c-2z-zb)(c-2z-zb-r)-2m.
```
Both of these fixed integers are nonzero when m is sufficiently large in terms of C: their first products are uniformly O(C²) (or a larger constant depending only on the finite parameter bank), while 2m grows. Therefore every such prime divisor of n-1 above the bounded exceptional factor list also gives both carries.

## The polynomial supplies the prime uniformly

Apply [Shorey–Tijdeman, On the greatest prime factors of polynomials at integer points, Introduction](https://www.numdam.org/article/CM_1976__33_2_187_0.pdf#page=2) to
```
f(K)=K(K²-rK-2m)=2m K(n-1).
```
The polynomial is integral and has three distinct roots: zero and the two nonzero quadratic roots. Their effective lower bound for the largest prime factor is a constant times (log_2 K)(log_3 K)/(log_4 K). After decreasing the constant, K comparable to sqrt(n) gives the stated bound in n. That prime eventually exceeds 2m and every listed resultant, so it divides K or n-1 and is forced to be a common witness. There are only finitely many r,z,c for the fixed surcharge ceiling, giving one constant across the entire fan family. No assertion about prime *values* of the quadratic is needed.

For the first two surcharge families, j=K-2 and K=2mq+s with s=2 or 3, the exclusion on the n-1 route simplifies: if j=0 then K=2 and p divides 2(2-s)-2m; if j=1 then K=3 and p divides 3(3-s)-2m. The general resultant formula is safer and keeps the companion mark for other rational slopes. For the s=2 fan there is also a direct linear factor at offset a=2m-2:
```
n-a=(q+1)(2m q+2-2m).
```
A prime p>4m dividing q+1 then has n mod p=a and j mod p=p-2m>a. Together with Stewart's smooth-gap theorem on K and 2m(q+1), this gives an alternative witness when i>=2m-1. Replay checked 12,574 direct linear-rail residues and 355 of these extra-offset residues.

Archive prompts: the theta cube-swap S-unit gap (707189b0), the Pollock resultant matching defect (750ccf77), and the shortest Snaky three-rail carry control (21a35e0d). They suggested treating a failed carry as a fixed resultant before asking a polynomial to supply a large prime.
