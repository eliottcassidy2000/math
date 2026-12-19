# Erdős #50: exact Hausdorff spectrum for right-hand power spikes

Let F be the limiting distribution function of φ(n)/n and let μ be its
probability measure. For x in (0,1), define the lower right local exponent
`a_+(x)=liminf_{h→0+} log(μ((x,x+h]))/log h`.
For every 0<a<1 and every nonempty open interval J⊂(0,1),

```
dim_H {x∈J : a_+(x) ≤ a}
  = dim_H {x∈J : a_+(x) = a} = a.
```

Equivalently the upper power-growth exponent of the right difference
quotient is 1−a on an exact level set of dimension a. In particular explicit
Cantor sets can exclude a finite positive derivative on a set of Hausdorff
dimension one in every interval (take a countable union with a tending to 1).
This is a size theorem for excluded points, not a solution of #50. At a=1
the exponent alone does not distinguish a zero quotient, a finite positive
limit, or subpower divergence.

The model and single-kernel estimate are from the earlier
[lacunary-kernel proof](https://github.com/eliottcassidy2000/math/blob/d29d2ad7f83a550906e587a2f16651c78b4ff212/05-knowledge/results/conjectures_io_totient_lacunary_kernels_20261129/README.md).
That construction used superlacunary primes to get examples with a_+=0.
Here the new step is to tune one fixed log-growth ratio and keep *all* the
prime choices in each band, then count not only cylinders but the gaps
between them. The underlying distribution and related local asymptotics
are discussed by [Tenenbaum and Toulmonde](https://doi.org/10.7169/facm/1229442631).

## 1. Universal upper bound: charge heavy dyadic cells

Fix b>a. Each point with a_+≤a has arbitrarily small h with
μ((x,x+h])≥h^b. Put 2^(−j−1)<h≤2^(−j). Its interval meets at
most two dyadic length-2^(−j) cells of positive length, so some such cell
has mass at least 2^(−(j+1)b−1). There are O(2^(jb)) such cells because
total mass is one. Include each heavy cell and its immediate neighbors to
cover the possible x at that scale. For every t>b the sum of t-powers of
these diameters over sufficiently large j tends to zero. Thus dimension
is at most b, and hence at most a. The distribution is continuous, so
endpoints do not affect the cell argument.

## 2. Log-geometric prime bands

Set A=1+1/a>2 and R_n=exp(L A^n). Start at a finite prime-product
center t_0 in J. Such centers are dense: take primes all beyond an
arbitrarily large cutoff, and use divergence of their reciprocal sum
to cross any prescribed log level with arbitrarily small increments.
For each n≥1 choose any prime q_n∈[R_n,2R_n]. Take L large so all bands
are disjoint, above the initial seed support, and every limiting product
x=t_0 ∏_{n≥1}(1−1/q_n) lies in J. Denote the resulting compact set by K.
Write t_n for the prefix product through q_n and D_n for its squarefree
prime kernel. Uniformly in the choices, with constants allowed to depend
on the seed and A,

```
h_n=t_n−x ≍ 1/R_(n+1),
log φ(D_n)=sum_(i≤n) log R_i + O(n)
          = (A/(A−1)+o(1)) log R_n.
```

The first estimate follows by bounding the relative deficit below by
1/q_(n+1) and above by the sum of the remaining reciprocals. For the
second estimate use φ(D_n)=∏_{p|D_n}(p−1).

Specify exactly the selected bits through Y=ceil(8t_n/h_n) in the
independent prime model. This is above q_n for large n. The probability
of that event is ∏_{p≤Y}(1−1/p)/φ(D_n). The expected omitted log weight
is at most 2∑_{m>Y}m^−2≤2/Y, so with probability at least 1/2 the
remaining product is large enough to lie strictly above x. Mertens'
product bound gives
μ((x,x+h_n]) ≳ 1/(φ(D_n) log R_(n+1)).
It follows that a_+(x)≤1/(A−1)=a, for every x in K.

## 3. The gaps are essential for a lower bound

Assign equal independent probability to the available primes in each
band and call the resulting measure on K ν. The prime number theorem
gives #choices at step n ≍ R_n/log R_n. The mass m_n of every level-n
cylinder is therefore R_n^(−A/(A−1)+o(1)).

In the coordinate −log x, two choices q≠q' at level j differ by at
least c/R_j² at the step where they separate, since
d/du (−log(1−1/u))=−1/(u(u−1)). The entire contribution from later
steps is O(1/R_(j+1))=o(1/R_j²). Thus different level-n cylinders
have distance at least c'R_n^−2, uniformly. The same separation holds
in x because the logarithm is bi-Lipschitz on the compact range used.

For a small interval I of length r, choose n so that
R_(n+1)^−1 ≤ r ≤ R_n^−1. The gap bound gives at most
O(1+rR_n²) level-n cylinders meeting I, and hence
ν(I) ≤ C m_n(1+rR_n²).
For r≤R_n^−2 and any s<a, divide this bound by r^s and use
r^−s≤R_(n+1)^s=R_n^(As). The exponent is negative since
As<A/(A−1). For r≥R_n^−2 the ratio is at most a constant
times m_n R_n² r^(1−s)≤m_n R_n^(1+s), which is bounded since
1+s<A/(A−1). Thus ν is s-Frostman for every s<a. Conversely
the entire K is covered by the level-n cylinders of diameter
O(1/R_(n+1)), yielding dimension at most a by direct count.

## 4. Exact level, not just a one-sided bound

The set {a_+<a} is a countable union of sublevel sets with
rational thresholds strictly below a. Each has dimension below a
by Section 1 and hence zero ν-measure by a suitably chosen s<a
in Section 3. Thus ν gives full mass to K∩{a_+=a}. That exact
level has dimension at least a, and Section 1 gives the reverse
bound. The construction works inside every J.

The shared mechanism with the [sparse-exception charging card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md)
is to choose scales where previously incurred costs sum in a geometric
series. Here that cost is log prime-product height. Unlike an all-order
graph deletion, the lower bound also needs a count of how many disjoint
children can hit a radius between two guard scales. No implication between
the underlying conjectures is asserted.
