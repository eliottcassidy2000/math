# Two measures on the two-star verifier: uniform demand and uniform cover

The [two-star labeled fiber formula](https://github.com/eliottcassidy2000/math/blob/adefe22e54f3bd4cd6561ae795794ed363ed12b4/research/two-star-extremal-verifier-one-extra-cover-fibers.md) explains the enormous variation in the number of one-extra covers despite a one-bit cost defect. There is a sharp asymptotic separation between a typical demand residue and the residue of a typical labeled cover.

Take left and right leaf counts m,n≥3, with gcd(m−1,n−1)=1, and G=mn−1. Count the fibers over one positive complete period of demand, e.g. k=1,...,G. Put λ=m/(m+n), and let h(x)=−x log x−(1−x)log(1−x). Along any sequence with m,n→infinity and λ tending to λ_0∈(0,1):

* For a **uniform demand residue**, the log of its fiber size divided by m+n converges in law to λ_0 h(U)+(1−λ_0)h(V), for independent uniform U,V on [0,1]. The mean tends to 1/2 nat per leaf, not log 2.
* For a **uniform labeled cover over the period**, the induced residue has entropy
```
H(K) = (1/2) log(mn) + log(pi e/2) + o(1).
```
A uniform residue instead has entropy log G. In a conventional mixed-radix address, after centering and scaling the two coordinates of the cover-induced residue converge to independent standard Gaussians. The signs and coordinates are read from the named stars; this is not a dynamical law for a phase decoder.

## The two heavy choices agree exactly

For the left-heavy shore, write a for the number of raised left leaves and b for the number of lowered right leaves. The paper's equation sends these pair counts to the unique residue satisfying
```
(n−1) k + n = n a + b  (mod G).
```
Uniqueness uses gcd(n−1,G)=gcd(n−1,m−1)=1. The feasibility check in the original formula applies to the positive full period, including the positive representative G of residue zero. The number of labeled choices for a,b is binom(m,a)binom(n,b). Write S_1=(n−1)k+n and S_2=(m−1)k+m. Then
```
S_2 = m+1−m S_1 (mod G).
```
If S_1=na+b, the right side is congruent to m(n−b)+(m−a). Swapping (a,b) with (n−b,m−a) preserves the binomial product, and gives an exact bijection on the allowed leaf-count pairs. Thus in every residue the two heavy shores have the same count, for all coprime imbalances, not just consecutive m,n. The total over the full period is exactly 2^(m+n+1).

## Uniform demand

A uniform k makes S_1 uniform modulo G. Represent it by its integer value s in [0,G−1], then by s=na+b with 0≤b<n. Away from a set of O(m+n) residues, its only representation in the full allowed rectangle 0≤a≤m, 0≤b≤n is this one: the overlap from b=n lies on a boundary and the wrap from s+G is confined to its first n+1 residues. Therefore for all but o(1) of the residues the fiber is exactly 2 binom(m,a)binom(n,b). Uniformly in a,b, Stirling in entropy form gives log binom(m,a)=m h(a/m)+O(log(m+1)), and likewise for n. The mixed-radix grid converges to two independent uniform coordinates. Fiber logs divided by m+n are uniformly bounded by log 2+o(1), so means converge as well, using integral_0^1 h(u)du=1/2.

## Uniform cover

By the heavy-shore bijection and the exact total count, sample independent A~Bin(m,1/2) and B~Bin(n,1/2) and push them through the congruence for S_1. This gives the cover-induced residue law. On the central event A in [m/4,3m/4], B in [n/4,3n/4], the map to the residue is injective, and its conventional quotient and remainder equal A and B. The exceptional event has probability exp(−Omega(min(m,n))). The residue therefore loses at most the entropy of the exceptional-event indicator plus the exception probability times log((m+1)(n+1)) relative to H(A,B), hence o(1). The ordinary binomial entropy asymptotic H(Bin(r,1/2))=(1/2)log(pi e r/2)+o(1), obtained by Stirling in the central window and binomial tail bounds, yields the displayed formula. The two central-limit statements follow from the independent binomials and the exponentially rare address exception.

Thus the same constant defect has either a broad entropy spectrum or a sharply biased observed residue, depending on which object is sampled uniformly. This is about repeatable probe multiplicity vectors, not ordered query transcripts.
