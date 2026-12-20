# The Poisson Lucas weight sum has a logarithmic recursion

The [exact Poisson folding law](https://github.com/eliottcassidy2000/math/blob/ac5137025cb0d753da7866459972623f48fae4eb/research/shannon-gilbreath-sparse-ring-exact-poisson-fold-and-six-site-tail.md) writes the sparse-ring tail as a sum over a binary code. That sum can be evaluated without enumerating any codewords. For a dyadic length N let W(N,s;t) be the weight enumerator of the first s Lucas rows on N positions, with 0≤s≤N. The recursion is
```
W(N,0;t)=1,                 W(N,N;t)=(1+t)^N,
W(2m,s;t)=W(m,s;t²)        for s≤m,
W(2m,s;t)=(1+t²)^m W(m,s−m;2t/(1+t²))   for s>m.
```
It uses at most log₂ N levels, each using only one smaller instance. For the Poisson tail take N equal to the least dyadic length at least s and t=sech(η/h)^(h/N).

Proof. The most significant binary digit splits the coefficient rows with index less than m as (x,x) and those of index at least m as (0,y). If only the first kind is present, every weight doubles. Otherwise the first m rows span every x, and y ranges over the first s−m Lucas rows on m sites. A coordinate with y=0 contributes 1+t² to the sum over x; a coordinate with y=1 contributes 2t. Summing over y gives the formula. The rational substitution is interpreted by polynomial expansion if 1+t²=0; in the Poisson law t is positive.

For a direct check of the intermediate phase, s=3 on N=4 gives W=1+6t²+t⁴. For s=5 on N=8 it gives W=(1+t²)^4+16t⁴. This closes the evaluation step for every intensity and every phase, and concerns synthetic sparse rings only.
