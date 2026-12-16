# Square-sum cutoff along the 7, 21, 63 ladder

Write M_j=7·3^j, n_j=(M_j−1)/2, with j starting at 0. Join distinct positive integers when their sum is a square; a ceiling H means the induced graph on [1,H].

## Exact three-edge access

The pair n_j,n_j+1 is never an edge, since v_7(M_j)=1. It has no common neighbor, since positive consecutive integers cannot both be squares. Thus distance 3 is optimal whenever it occurs. The least ceiling allowing distance 3 is **13, 38, 32, 229, 284, 913** on j=0,…,5 respectively, and is **n_j+1 at every j≥6**. In particular 31→5→4→32 uses only [1,32], while 10→26→38→11 cannot be improved to a three-edge path under 38. The ceiling is for shortest (three-edge) paths, not connectivity by a longer path.

Use a²+c²−b²=M_j, with internal vertices u=a²−n_j, v=c²−n_j−1. Then the three edge sums are a²,b²,c². If M is scaled by D², the change of internal vertices is

    u' = D²(u−1/2)+1/2,     v' = D²(v+1/2)−1/2.

Thus a witness with 1≤u,v<n_j, distinct, stays internal and distinct. On even j≥2 start from (a,b,c)=(6,3,6) at j=2, because 36+36−9=63. On odd j≥7 start from (98,64,99) at j=7, because 98²+99²−64²=15309; the intermediate vertices are 1950 and 2146, both below 7654. Scale the corresponding seed by D=3^((j−2)/2) or D=3^((j−7)/2). These witnesses attain the absolute lower ceiling n_j+1.

The even/odd separation is sharp for the *equal outer squares* chart. If a=c, then 2a²−b²=M_j; reducing mod 3 shows that a and b must both be divisible by 3 whenever 3 divides the norm. Removing common factors gives even valuation. Conversely on every even j there is a positive equal-outer witness, using (4,5,4) at j=0 and (6,3,6) at j=2 and higher. So the symmetric chart never works on odd rungs, whereas the asymmetric chart eventually works all the way down to the smallest ceiling.

Finite replay for j=0,…,5 (the proposed cap both bounds the search and supplies a witness):

    from math import isqrt
    caps = (13, 38, 32, 229, 284, 913)
    for j,H in enumerate(caps):
        n = (7*3**j-1)//2
        heights = []
        for a in range(isqrt(n)+1,isqrt(n+H)+1):
            u = a*a-n
            for c in range(isqrt(n+1)+1,isqrt(n+1+H)+1):
                v = c*c-n-1
                if len({n,n+1,u,v}) != 4:
                    continue
                if isqrt(u+v)**2 == u+v:
                    heights.append(max(n+1,u,v))
        assert min(heights) == H

## What is shared across the other readings?

* Collatz: n_{j+1}=3n_j+1 and the paired upper endpoint u_{j+1}=3u_j−1. For j even the lower endpoint is odd and the actual plus shortcut sends it to n_{j+1}/2. For j odd the upper endpoint is odd and the minus shortcut sends it to u_{j+1}/2. Centering both recurrences gives M_{j+1}=3M_j. This alternates between signed rails and is not a single positive Collatz trajectory.
* Chan–Pak: 7 and 21 are the two established exceptions. An explicit 63-path tournament has outgoing neighbor bitmasks (98,56,187,17,1,24,190,59) for vertices 0,…,7, with Hamilton-path terminal counts (1,5,1,19,24,10,1,2), obtained by appending a vertex to each directed subset path. An ordered sum with a cyclic triangle multiplies the total by 3 (each path concatenates its two blocks in order), giving every j≥2. See [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) and the [repository's gap discussion](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md).
* Zsigmondy: 7 is primitive at Mersenne index 3, but 63 has no primitive divisor at index 6 (3 occurred at index 2 and 7 at index 3). These are the only two rungs that are Mersenne numbers. Indeed 7 divides 2^k−1 only for 3|k; if j>0 then k is even, so k=6t. The coprime odd factors 2^(3t)−1 and 2^(3t)+1 multiply to 7·3^j. The latter is 2 mod 7, so must be a power of 3 and forces t odd. The former is then coprime to 3 and must equal 7, giving t=1 and j=2. The middle 21 is instead 1+4+4², where the new prime 7 has order 3 for base 4 and the factor 3 is old. See the [Zsigmondy statement](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/00CB15A420148CB9BE84C79DA82DEB03/S0308210520000062a.pdf#page=4).

**Difference in lifting rules:** tournament concatenation advances one rung at a time. The fixed square-sum chart advances two at a time, and needs a separate witness on the odd side. Primitive-divisor status turns on which exponential sequence and index produced the numeral, not merely the shared multiplier 3.
