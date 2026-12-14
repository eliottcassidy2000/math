# Shared two-point motifs: odd-noise surcharge is the independence defect

[Hadamard's shared motifs {0,1} and {0,2}](https://github.com/eliottcassidy2000/math/commit/990212d46027b51ce30cef87ffe11b1b543702) have exact odd-multiplicity surcharge 1/6. The same computation can be made for any finite family of two-point motifs, and has a closed form for two distances.

Let S be a nonempty finite set of positive distances, and let α(S) be the maximum periodic density of a set of integers with no pair at a distance in S. The maximum exists by the finite minimum/maximum mean-cycle formula (record the last max S bits). The optimal raw shared multiplicity density is
```
m even: m/2;
m=2k+1: k+1−α(S).
```

**Proof.** Pass to a periodic optimum via the finite memory of a motif, capping marks at m. Its period can be multiplied so it exceeds twice the largest distance, making the cyclic distance graph simple and regular. Even m follows by counting a single distance and using the constant m/2. For odd m, clip every mark to the interval [k,k+1]. The resulting cover is feasible: the only forbidden clipped edge would have two original endpoints at most k. For j≥1 the neighbors of the vertices with marks at most k−j all have marks at least k+1+j. In a regular graph every vertex set has at least as many neighbors as vertices, by double-counting incident arcs. Thus the loss on clipping from above is at least the gain on clipping from below, after summing these thresholds. The clipped sites of value k form an independent set, and every independent set supplies such a cover. This proves the formula.

**Two distances.** For S={a,b}, let a',b' be the coprime distances obtained by dividing by gcd(a,b); dilation splits into identical independent residue classes, so the density is unchanged. Put n=a'+b'. Every interval of n consecutive sites carries an n-cycle: place the sites around the cycle by stepping a' modulo n. Ordinary consecutive differences along this cycle are a' or b', so an independent set meets each such interval in at most floor(n/2) sites. Conversely a maximum independent set on this modular cycle lifts periodically to an independent set on ℤ, because all edges of the distance graph reduce to cycle edges. Therefore α=floor(n/2)/n and the exact odd surcharge is 0 for even n and 1/(2n) for odd n. Examples: distances 1,2 give 1/6; distances 2,3 give 1/10. For all distances 1,…,r the analogous clique bound is tight at α=1/(r+1).

This connects the shared noise budget to an ordinary circulant independence problem, rather than treating each distance's optimal schedule separately. It does not concern actual prime gaps. The result is for raw shared samples, not automatically for paired queries.
