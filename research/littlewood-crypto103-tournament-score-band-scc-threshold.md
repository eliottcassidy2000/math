# Sharp score-band extension of the regular two-thirds SCC cutoff

Ordered session 144/223, manifest 000103-o2h-constant-loss, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tournament extremal geometry extending 101 and 102.

For any tournament on n vertices, let mu=(n-1)/2 and Delta=max_v |d^+(v)-mu|. If deleting k vertices U leaves a nonstrong induced subset S of size j=n-k, take a nonempty one-way cut A→B of S, sizes a,b. Summing scores (or indegrees) exactly gives
sum_{v∈A}(d(v)-mu)=a(b-k)/2+e(A,U),
sum_{v∈B}(mu-d(v))=b(a-k)/2+e(U,B).
Therefore b<=k+2Delta and a<=k+2Delta. Hence
**j <= (2n+4Delta)/3.**
Every larger induced subset is strong. At Delta=0 this recovers the sharp regular two-thirds threshold.

## Equality and sharpness
If equality occurs, both a=b=k+2Delta, every A score equals mu+Delta, every B score equals mu-Delta, and the leak arcs e(A,U),e(U,B) vanish. Thus the whole tournament is the cyclic join A→B→U→A, and both A,B are internally regular. The deleted part U need not itself be regular unless Delta=0 or further score restrictions are imposed.

For any positive odd k and integer Delta>=0, choose regular tournaments in blocks of sizes a=b=k+2Delta and k, with those cyclic joins. All A scores are mu+Delta, all B scores mu-Delta, all U scores mu. This attains the bound exactly for n=3k+4Delta and a nonstrong subset A∪B of the stated critical size. The construction needs no asymptotics.

## Quadratic deficit lower bound
Let V=sum_v (d(v)-mu)^2. Cauchy on the two shores and the nonnegative leak counts give
4V >= a(b-k)_+² + b(a-k)_+².
Thus for any specified n,j, minimizing this elementary expression over integer 1<=a<=j-1 with b=j-a is a universal necessary cost of a nonstrong subset. There are only four meaningful candidate locations: a=1, a=j-1, the boundary a=k (and symmetric j-k) when valid, and the most balanced split a=floor(j/2). Indeed for a,b>=k the expression equals ab(j-4k)+k²j; for a<=k<b it is a(j-k-a)^2, whose derivative changes from positive to negative at most once on its positive interval, so its minimum there is at an endpoint. The bound can be sharp in the cyclic regular-block equality construction above, where V=2a Delta². It is not claimed sharp for every integer choice of n,j.

Three roots: Chan–Pak style score/arc information constraints, regular tournament Gram-defect spectra, and Gilbreath staircase boundary leakage. This gives a sharp robust cutoff under a compact maximum-score band, with exact equality geometry rather than just an asymptotic threshold.
