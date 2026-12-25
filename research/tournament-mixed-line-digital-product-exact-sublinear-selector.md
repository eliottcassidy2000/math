# An exact sublinear membership algorithm for the mixed-line digital-product selector

This is a constructive next step for the finite mixed marked-block coverage program, not an all-order coverage proof. It takes the two-integer form and binary recurrence from the named physical line compiler, which is summarized in the [bulk law](https://github.com/eliottcassidy2000/each-problem/commit/aecce74b3f652834595de0a966c510fa76a3e386). It also retains the same exact independent endpoint stocks as the [two-port coefficient cube](https://github.com/eliottcassidy2000/math/commit/ffbb9e70f44ff2a6bd746cb7e4acf256015af6b5).

Write B(n) for the ordinary singleton-root H count on the binary expansion of n, with B(0)=1:
    B(2n+1)=B(n),   B(2n)=B(n)+n+(n mod 2).
In particular 1<=B(n)<=n+1 for all n, by induction.

For a fixed physical marked profile (h,w,V,U,L0,R0,D), the H-count for positive binary shores L,R is

    F(L,R)=wLR+VL+UR+h[B(L)+B(R)]
           +(L0-h)(1-R mod2)+(R0-h)(1-L mod2)+D.

Here h,w>0 and U,V,L0,R0,D>=0, from their literal path counts. These conditions imply F(L,R)>=wLR, because the two B terms cover both possible negative parity terms. Thus for target T any interior witness has LR<=T/w. The old direct membership scan could require order T log T pairs.

## Exact low-digit peeling

For d=2^k, 0<=r<d, write R=du+r and let r_j be bit j of r. Define
    a_r=sum_{0<=j<k, r_j=0} 2^(k-j-1),
    b_r=sum_{0<=j<k,r_j=0} floor(r/2^(j+1))
         +sum_{0<=j<k-1,r_j=0} r_(j+1),
    J_r=1-r_(k-1).
Then successive applications of the binary recurrence give

    B(du+r)=B(u)+a_r u+b_r+J_r (u mod2).

The linear coefficient a_r is the k-bit reversal of the complement of r. The terminal bit J_r is not recoverable from a_r's magnitude without the code length/mark, and it carries the parity of the remaining high word. This exact reversal-and-carry formula is why one must keep the named binary coordinate instead of treating the digital term as independent noise. It also works for u=0.

## Target solver with O(sqrt(T) log T) candidate addresses

By swapping the two shore labels and their corresponding profile coefficients if needed, search L<=R, so L<=sqrt(T/w). Fix L. Put
    M=floor(T/(wL)), A=wL+U,
    C=VL+hB(L)+(R0-h)(1-L mod2)+D,
    E=L0-h.
Then F(L,R)=A R+hB(R)+E(1-R mod2)+C. A>0, and R<=M. Choose d the smallest power of two at least max(2,sqrt(hM/A)). For each r=0,...,d-1, R=du+r and its parity is now fixed by r because d is even. The peeled expression is

    F=(A d + h a_r)u + K_r + h[B(u)+J_r (u mod2)],
    K_r=A r+h b_r+E(1-r mod2)+C.

Since 0<=u<=floor(M/d)=Q, the final bracket, times h, lies between h and h(Q+2). Therefore a necessary integer interval for u is

    ceil((T-K_r-h(Q+2))/(A d+h a_r)) <= u
    <= floor((T-K_r-h)/(A d+h a_r)).

Intersect with [0,Q] and L<=du+r<=M. Its width is at most h(M/d+1)/(A d) <= 1+h/(2A), so only O_B(1) candidates remain for each r. Evaluate the exact original F on each; this is an exhaustive decision procedure with a literal witness, not a relaxation.

The number of r per L is O_B(1+sqrt(T)/L), since hM/A<=hT/(w²L²). Summing over L<=sqrt(T/w) and searching both orientations gives O_B(sqrt(T) log T) candidate addresses. Evaluating the binary recurrence and bit reversal adds at most another O(log T) elementary arithmetic factor. All constants depend only on the fixed profile; a finite menu preserves the complexity order. If an eligible endpoint L=0 is used, the same derivation applies with A=U>0 and M=floor(T/U) (a valid root-to-block contact implies U>0); likewise R=0 with V>0. A double-zero shore is a single directly checked template. Endpoint eligibility is an independent physical condition, not conferred by satisfying F alone.

## Exact replay

```python
from math import isqrt
def B(n):
    z=1
    while n:
        u=n//2
        if n%2==0:z+=u+(u%2)
        n=u
    return z
def F(L,R,p):
    h,w,V,U,L0,R0,D=p
    return w*L*R+V*L+U*R+h*(B(L)+B(R))+(L0-h)*(1-R%2)+(R0-h)*(1-L%2)+D
def peel(r,k):
    a=b=j0=0
    for j in range(k):
        if (r>>j)&1:continue
        a+=1<<(k-j-1);b+=r>>(j+1)
        if j+1<k:b+=(r>>(j+1))&1
        else:j0=1
    return a,b,j0
def scan(T,p):
    h,w,V,U,L0,R0,D=p
    for L in range(1,isqrt(T//w)+1):
        M=T//(w*L);A=w*L+U
        C=V*L+h*B(L)+(R0-h)*(1-L%2)+D; E=L0-h
        d,k=2,1
        while d*d*A<h*M:d*=2;k+=1
        Q=M//d
        for r in range(d):
            ar,br,J=peel(r,k)
            denom=A*d+h*ar
            K=A*r+h*br+E*(1-r%2)+C
            lo=max(0,-(-(T-K-h*(Q+2))//denom))
            hi=min(Q,(T-K-h)//denom)
            for u in range(lo,hi+1):
                R=d*u+r
                if L<=R<=M and F(L,R,p)==T:return L,R
def solve(T,p):
    ans=scan(T,p)
    if ans:return ans
    h,w,V,U,L0,R0,D=p
    ans=scan(T,(h,w,U,V,R0,L0,D))
    return ans[::-1] if ans else None
```

The ceiling expression in the code is the exact integer ceiling of (T-K-h(Q+2))/denom, including a negative numerator. For the marked six-site coefficient cube the independently enumerated profiles (h,w,V,U,L0,R0,D) are:

    (9,168,118,100,7,9,73), (9,168,118,100,9,7,75),
    (9,168,59,41,0,2,21), (9,168,59,41,2,0,23),
    (9,168,100,118,9,7,73), (9,168,100,118,7,9,75),
    (9,168,41,59,2,0,21), (9,168,41,59,0,2,23).

Compared the solver against brute enumeration for selected odd targets through 10000 for all eight profiles, and replayed 160 larger guaranteed inputs. 4,696 exact membership comparisons and 84,743 candidate checks with the equivalent adaptive version that also permits d=1 and retains its separate parity correction; no misses or false positives. The published d>=2 version avoids that extra parity branch.

## Why this helps, and what remains

[Old binary gnomon stock](https://github.com/eliottcassidy2000/math/commit/7e7fb287b5c67b3726d8445819b7f56e543982dd) and [named apex stock](https://github.com/eliottcassidy2000/each-problem/commit/5b771f02be143b0d29772c43db5487586086b701) distinguish the quadratic stock from endpoint correction. [Marked Fourier recovery](https://github.com/eliottcassidy2000/math/commit/58016febb5a8bbefc9353e8ed369ff384ae2b787) also gets an exact reader only after retaining an address. Here peeling the short binary ends produces a linear high-quotient enclosure on the actual physical selector. This is a deterministic sublinear *membership* algorithm, with actual witness extraction. It does not prove every sufficiently large admissible odd target has a representation. The next step is a simultaneous existence argument for at least one low-address cell, or an exact rewrite that turns a successful cell into a successful cell for the next target.
