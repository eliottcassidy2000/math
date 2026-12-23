# Exact normalized spectrum and log-periodic spectral dimension of the Rule30 quotient graph (126)

Manifest only: 000126-random-oracle-two-party-computation, tree c5b825cf68e247780375f3a781f13262cd6b2302. Independent public graph spectra, not cryptographic analysis. The literal full-layer graph of [124](https://github.com/eliottcassidy2000/math/commit/00d25e356984f55c724bbbdd9cab177c8c9d814f) replaces every edge by two serial doubled segments. Its normalized adjacency has an exact dyadic half-angle recursion, quite different from the uniform spanning-tree covariance spectrum of 125.

Start with one vertex and m=1 or2 loops. After h substitutions the numbers of labeled physical edges and vertices are E_h=m4^h, V_h=1+m(4^h-1)/3. Each subsequent graph is bipartite between previous vertices and the new middle vertices. Parallel doubling has no effect on normalized transition probabilities. From an old vertex choose a uniformly random incidence, then from its edge midpoint choose either endpoint with equal probability. Thus the two-step old-vertex walk is exactly (I+P_old)/2. This includes loops, using their two incidences.

## Complete spectral decimation
The normalized adjacency is block off-diagonal, with two-step block (I+P_old)/2 up to diagonal similarity. Every old eigenvalue lambda>-1 yields two new eigenvalues +-sqrt((1+lambda)/2), preserving its multiplicity. The remaining dimension consists of zeros. Indeed the singular values of the normalized incidence block are the indicated square roots. At h>=2 the old graph is connected bipartite, with precisely one -1 eigenvalue, so the new zero multiplicity is E_(h-1)-V_(h-1)+2. At h=1 the starting P=[1] yields +-1 and m-1 zeros. This gives the full multiset at arbitrary h.

For m=1 and h>=2 the nontrivial positive-largest eigenvalue is cos(pi/2^(h-1)), hence normalized one-sided spectral gap is 1-cos(pi/2^(h-1)); h1 has only eigenvalues +-1. For m=2 it is 1-cos(pi/2^h) for all h>=1. In either case the gap is order 4^-h, reciprocal to the number of physical edges, not inverse to the square of that number. Periodicity of the bipartite random walk remains; use the lazy version for mixing.

## Limiting spectral law
A newly born zero of age k has exactly 2^k descendants at angles (2i+1)pi/2^(k+1), i=0,...,2^k-1, via the half-angle rule. Since the zero birth multiplicity is asymptotically half the graph's vertex count, each such atom at fixed age k has limiting mass 1/(2*4^k). These masses sum to one over k,i, proving weak convergence by finite-age truncation. The limiting measure is purely atomic, with dense support in [-1,1]; endpoints +-1 each individually have mass zero.

Near the upper spectral edge write lambda=cos(pi x), 0<x<1/2. Then its upper-tail mass, including the boundary, is exactly
 F(x)=(1/2) sum_(k>=0)4^-k floor(2^k x+1/2).
The count simply selects odd dyadic angle numerators <=2^(k+1)x. It satisfies F(x/2)=F(x)/4 for x<1/2, so F(x)/x² is multiplicatively 2-periodic and bounded above and below away from zero. It is NOT constant: directly summing the geometric tails, F(1/4)=3/16, giving ratio 3; F(3/8)=15/64, giving ratio 5/3. These distinct phases persist down all dyadic subsequences. Since 1-cos(pi x)~pi² x²/2, the integrated edge spectral mass is order epsilon, with a genuine log-periodic factor (edge exponent corresponding to spectral dimension two). No universal continuum power-law coefficient exists.

## Replay
Construct the first four graph refinements literally with m=1. Numerical eigenspectra agree with exact decimation: h1 +-1; h2 +-1 and four zeros; h3 +-1, four each +-sqrt(1/2), twelve zeros; h4 additionally four each +-cos(pi/8), +-cos(3pi/8), twelve each +-sqrt(1/2), and 44 zeros.
```python
import numpy as np
n=1;E=[(0,0)]
for h in range(1,5):
 R=[]
 for u,v in E:
  R.extend([(u,n),(u,n),(n,v),(n,v)]);n+=1
 E=R;A=np.zeros((n,n))
 for u,v in E:A[u,v]+=1;A[v,u]+=1
 d=A.sum(1);B=A/np.sqrt(d[:,None]*d[None,:]);z=np.linalg.eigvalsh(B)
 vals,c=np.unique(np.round(z,8),return_counts=True)
 print(h,n,list(zip(vals,c)),1-z[-2])
```

Roots: [Moore pentagon common spectral degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-pentagon-spectrum-shared-integer-degree.md) combines local occupancy with spectral constraints; here the graph recursion closes the spectrum exactly. [Sierpiński ramp split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-gasket-two-ramp-split-law.md) has an exact dyadic mass scaling law on a different carrier; [laminar tree Cantor movement](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tree-reveal-laminar-classes-cantor-movement-spectrum.md) shows why nested discrete levels have nontrivial limiting faces. Hadamard's peer cubic radial-tree gap at radius35 uses another exact graph spectral threshold. This graph is the Rule30 observable matroid carrier, not the physical CA transition graph or a degree-57 Moore graph.
