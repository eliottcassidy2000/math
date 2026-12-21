# Two equal long runs and one shorter run give the three-short wheel bound 19/50

The [orthogonal lower sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) gave the coefficient log(3/2)≈0.405465 for equal runs. Allowing the third run to be shorter lowers the coefficient for log B divided by dyadic depth to **19/50 = 0.38**. Still use exactly three equal short gaps. This is an unconditional wheel-admissibility upper bound, not consecutive-prime occurrence.

At depth t=2^n with n odd put M=(t−2)/3. Take the word A B^r A B^r A B^s with
```
 a=57/50, c=18/25,  r=floor(aM), s=3M−2r, s/M→c.
```
It has t+1 input gaps and is hot at depth t: Lucas sees its first gap A and its final gap B, which differ. Let B be the primorial through bM with any fixed b>a sufficiently close to a. The rank at small primes is handled by A≡0 mod 6; at other primes dividing B, the four possible residues 0,A,2A,3A cannot fill a prime ≥5. At unforced primes through αM, α=a+c=93/50, impose A/B≡−r. Then the three runs align (the first two runs have the same length and the last is shorter) and their residue union already contains the isolated zero. So these primes also admit the word. This leaves exp((2b−α+o(1))M) choices of A in the early progression.

## Exact limiting tail profile

Scale a tail prime by M to x∈(α,3). After a common rotation, the three long-run starts are 0,d,2d modulo x, with arc lengths a,a,c. The isolated offset can affect only O(1) integer phases per prime: a configuration whose arcs omit exactly one residue is at an endpoint of one of finitely many affine gap inequalities; if an arc gap is constant on a whole interval of d, that gap is a difference involving d, 2d, or their negatives and hence is not a constant except in a containment case, where the relevant uncovered length is x minus a fixed arc length, bounded away from one residue in this tail. Rounding run lengths and arc boundaries therefore changes the profile by O(1/M), uniformly away from the finitely many breakpoints, which suffices for the weighted integral.

For d=e∈[0,x/2], the first two arcs connect iff e≤a. If e>a, wrapping the short third arc back to the gap would require e≥x−c, impossible since x>2c. In the connected case the covering condition is max(e+a,2e+c)≥x. Hence
```
 max(0,min(a,x/2)−min(x−a,(x−c)/2))
```
is the positive-side forbidden length. For d=−e the sorted starts are 0,x−2e,x−e, with lengths a,c,a. The last interval must reach the end, so e≤a. If e≤c, the two last arcs touch and the first must reach their start: e≥(x−a)/2. If e>c, the first must reach the last start directly, e≥x−a. Since x≥a+c, these two ranges are disjoint apart from endpoints. Thus the total forbidden length is
```
  (3−x)/2 + (a+2c−x)_+/2,      α≤x≤3.
```
To check simplification, x≥α>2a−c makes the positive lower cutoff (x−c)/2. The positive contribution plus the late negative interval is (3−x)/2 both below and above x=2a. The early negative interval contributes exactly the second term.

Dividing by x and integrating, the tail mean is (I+o(1))M/log M, where with q=a+2c=129/50,
```
 I= (3α/2) log(q/α) − (q−α) + (3/2)log(3/q) − (3−q)/2.
```
The strict inequality is α/2+I<1.13916<a=1.14. For example it is certified by bounding each log with the first 30 terms of 2Σ w^(2j+1)/(2j+1), w=(z−1)/(z+1), and tail ≤2w^61/[61(1−w²)].

The quadratic lower polynomial from the linked sieve has degree just above 2I·M/log M and coefficient norm exp(o(M)). Thus its transferred CRT rounding costs exp((2I+o(1))M), while the surviving main count has exponent 2b−α>2I. A valid A∈(0,B) exists for all sufficiently large odd dyadic exponents. Letting b decrease to a gives a/3=19/50 as claimed. This uses the same named-phase [gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md): matching early phases is necessary for the clean alignment, but the tail budget is set by overlap geometry, not the number of clocks.
