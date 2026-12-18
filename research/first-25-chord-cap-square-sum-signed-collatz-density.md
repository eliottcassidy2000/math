# The chorded 1/8 wedge: square-sum edges versus signed Collatz marks

Use the sorted positive endpoint pair (x,y), x>y>0, as a **single edge** of the square-sum graph when x+y is a square. This places the edge in one octant of the endpoint plane, not at a vertex of the original graph. Cut the radius-R octant along the segment from (R,0) to (S,S), S=floor(R/sqrt(2)), and call the part on the far side of the line the cap. Thus its exact integer predicate is Sx+(R-S)y >= SR. A *primitive* edge has gcd(x,y)=1. A *signed mark* means the odd-to-odd step y=(3x+s)/2^a, s=+1 or -1, a>=1, exact valuation; self loops are excluded.

These definitions use the chord/Young-diagram request, the [Gaussian–Eisenstein first-25 atlas](https://github.com/eliottcassidy2000/math/blob/d6c1bdcba1bf2716108e4cda3eb0f6a0de80144f/research/fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md), the [actual 144 and 1440 seed rails](https://github.com/eliottcassidy2000/math/blob/710aabd91057212c09df20a8cd2a5e18f880ef94/research/collatz-144-1440-actual-seeds-signed-join-and-square-exit.md), and the [first-25 primitive lattice gluing law](https://github.com/eliottcassidy2000/math/blob/3b8be3d85e4764459f2682343ae84197d0aa532d/research/first-25-farey-saturated-lattice-projective-cover.md). The hexagonal Farey square-sum constraint and the Collatz square-sum constraint are different: here a linear relation is marked, not a determinant-one relation. As in the [110-halving ideal/unit comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md), the sign stays fixed while the common integral witness is being read.

## 1. Curry by the sum k²

Write x=k²−y, and let M=2R²−k⁴. If M>=0 then y lies in the interval from max(1, (k²−sqrt(M))/2) to k²/2, with the latter endpoint excluded. In the cap cut the interval further by

    y <= S(k²−R)/(2S−R).

This is an exact count by interval endpoints, not by the usual disk discrepancy. Primitivity amounts to gcd(y,k)=1. The full octant and the cap each have c R^(3/2)+O(R) edges, where c is the integral of their normalized interval length in t=k/sqrt(R). The primitive count is c R^(3/2)/ζ(2)+O(R). Explicitly let b=1/sqrt(2), h(t)=t²/2 and l(t)=max(0,(t²−sqrt(2−t⁴))/2) for 0<=t<=2^(1/4). Integrate h−l in the whole octant or max(0,min(h,b(t²−1)/(2b−1))−l) in the cap, zero outside this t range. Both constants are positive.

Proof of the error: replacing S by bR displaces the extra slice endpoint by O(1) uniformly, and integer rounding costs O(1) per slice. For primitives the arithmetic count is (φ(k)/k) times interval length with error O(τ(k)); summed up to O(sqrt(R)) this is O(sqrt(R) log(2R)). Write φ(k)/k=Σ_(d|k) μ(d)/d. Each of the two normalized weights is continuous, vanishes at both ends, piecewise smooth, and at the right endpoint has first and second derivative bounded by O(dist^(-1/2)) and O(dist^(-3/2)). For mesh δ the sum minus δ^(-1) times the integral is O(sqrt(δ)): the final cells cost O(sqrt(δ)), smooth internal junctions cost O(δ), and the remaining trapezoid error after division by δ is bounded by O(δ∫_(dist>=δ) |w''|)=O(sqrt(δ)). Apply this with δ=d/sqrt(R), summing 1/d times each error; the resulting dimensionless error is O(1), since Σ_(d<=X)d^(-1/2)=O(sqrt(X)). The main coefficient is Σ μ(d)/d²=1/ζ(2), and extending its truncated series costs O(R) in the edge count. The unrestricted case is the same mesh calculation with d=1.

## 2. The signs use disjoint parity lanes

Put D=2^a+3, Q=2^(2a)+9. The unique candidate with square sum k² is

    x=(2^a k²−s)/D,  y=(3k²+s)/D.

It is integral and both endpoints are odd exactly when k is even and 3k² ≡ −s mod D. Then a is automatically the exact valuation. The relation makes gcd(x,y)=1. Let r_s(a) denote the number of roots of 3k² ≡ −s mod D (parity is not yet imposed). As D is coprime to 6, all roots are simple at every prime and Hensel lifting gives r_s(a)=2^ω(D) or 0, depending on whether (-3s/p)=1 for every p|D.

* For s=+1, a odd cannot work: all primes of D would be 1 mod 3 whereas D would be 2 mod 3. Every even a>=2 works, since D=(2^(a/2))²+3, forcing (-3/p)=1 at every p|D.
* For s=-1, a=1 fails at 5. Every even a>=2 also fails: the previous sum-of-squares identity forces the primes to be 1 or 7 mod 12, and D≡7 mod 12 forces at least one 7 mod 12. For odd a>=3, D=2(2^((a−1)/2))²+3 forces (-6/p)=1. Combining this with (3/p)=1 gives p≡1 or 11 mod 24, and these classes suffice. For example a=3 and 7 work, a=5 fails at 5 and a=11 at 7. Each surviving phase has 2^ω(D) even-k classes modulo 2D.

All positive solutions except the + fixed point x=y=1 satisfy x>y, since eligible a>=2. No unordered non-loop edge is marked by both signs: if the same x,y occur, their halving multipliers differ by 2/y, so y=1, and two positive powers of 2 differ by 2 only for 2 and 4; these give the excluded fixed point.

## 3. A different scale inside the very same cap

For each sign and either domain, the count of marks is

    sqrt(R) Σ_(a>=1) [r_s(a)/(2D)] W(a) + O_epsilon(R^epsilon),

where the whole octant uses W(a)=sqrt(D)/Q^(1/4). The cap uses

    W(a)=sqrt(D)/Q^(1/4) − sqrt(bD/(b 2^a+3(1−b))),

with the same b. Every summand weight in the cap is strictly positive: the limiting ray of slope 3/2^a cuts the interior of the circular segment in nonzero length. The arcs counted at fixed a are a single common CRT condition, not two independently liftable endpoint tests.

Proof: (x,y) differs from (2^a,3) k²/D by (-s,s)/D. The full radius cutoff determines an interval in k whose upper endpoint is sqrt(R) sqrt(D)/Q^(1/4)+O(R^(-1/2)), uniformly. For the cap the line inequality sets its lower endpoint to sqrt(R) sqrt(bD/(b 2^a+3(1−b)))+O(R^(-1/2)), uniformly, including replacement of S/R by b. Each residue modulo 2D contributes its interval length divided by 2D to O(1). All actual phases have 2^a <= 3R+1 because y>=1. For any eta>0, 2^ω(D) <<_eta D^eta (separate the finitely many primes below 2^(1/eta) in the divisor product). Thus per-class errors total O_eta(R^eta), and the extension of the main series beyond floor(log2(3R+1)) costs O_eta(R^(-1/2+eta)) since W is uniformly bounded. Finite small roots and the excluded loop affect O(1).

The two families are only a Θ(R^-1) fraction of the primitive square-sum edges, even when confined to the chord cap. On the original board 1..N, the same interval proof for marks holds with x<=N in place of the disk, so either signed family contains O(sqrt(N)) edges there. In particular a Hamiltonian square-sum path would need N−O(sqrt(N)) edges not covered by either single odd Collatz step. This does not rule out longer Collatz joins being useful, nor prove Chan–Pak or the Gauss circle bound.

## Exact samples and replay

R | octant edges | primitive | plus | minus | cap edges | cap primitive | cap plus | cap minus
--|--:|--:|--:|--:|--:|--:|--:|--:
25 | 24 | 18 | 1 | 1 | 0 | 0 | 0 | 0
144 | 400 | 252 | 2 | 1 | 36 | 24 | 0 | 0
1440 | 12716 | 7757 | 8 | 4 | 977 | 604 | 0 | 1

The sole marked cap edge at R=1440 is 1283→481 on the minus rail, with three halvings and square root 42: 3·1283−1=8·481 and 1283+481=42². This is an actual named occurrence of 42, not a count inferred from an unrelated 42-object.

    from math import isqrt, gcd
    for R in (25,144,1440):
        S=isqrt(R*R//2)
        rows=[[0]*4,[0]*4]
        marked_cap=[]
        for k in range(2,isqrt(isqrt(2*R*R))+1):
            n=k*k
            for y in range(1,(n+1)//2):
                x=n-y
                if x*x+y*y>R*R: continue
                primitive=(gcd(x,y)==1)
                marks=[]
                for sign in (1,-1):
                    h,r=divmod(3*x+sign,y)
                    marks.append(primitive and x%2==y%2==1
                                 and r==0 and h>1 and h&(h-1)==0)
                add=(1,primitive,*marks)
                cap=S*x+(R-S)*y>=S*R
                for j in range(1+cap):
                    for i,v in enumerate(add): rows[j][i]+=v
                if cap and any(marks): marked_cap.append((x,y,k,marks))
        print(R,rows,marked_cap)
