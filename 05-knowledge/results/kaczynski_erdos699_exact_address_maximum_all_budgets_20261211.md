# Exact maximum number of #699 addresses at every budget

Let H=lambda/2 be the half-side of the address square, and count primitive lattice vectors up to sign over all unimodular lattices. The exact maximum, including boundaries, is
```
1                         for 0<H<1/sqrt(2),
2                         for 1/sqrt(2)<=H<1,
floor(2 H²)+2             for H>=1.
```
In particular for every k>=4, the threshold for k directions is lambda=sqrt(2(k-2)). The thresholds for three and four coincide at lambda=2. This completes the finite-threshold sequence and strengthens the previous eventual maximum. It is a geometric result, not a prime witness theorem.

## The parity removal pays all row roundings

Use the shortest-vector coordinates of the previous cusp note: v=(u,kappa u), 0<=kappa<=1, t=Hu, u<=1 by Minkowski. Row m has horizontal width H ell_kappa(m/t); its lattice step is u. Set k=floor(t(1+kappa)), the number of positive rows geometrically available, including a possible singleton boundary. For H>=1 the primitive row zero contributes one direction. On odd m count all integers (upper bound); on even m the basis coefficient r must be odd, so count at most one-half of the interval length plus one. Set
```
A = (1/t) sum_{m>=1} ell_kappa(m/t),
E = (1/t) sum_{m>=1} ell_kappa(2m/t).
```
The positive rows therefore contribute at most H²(A-E/2)+k. For k>=2 we will prove
```
t²(2-A+E/2) >= k-1.                    (*)
```
Since H>=t, this bounds the positive contribution by 2H²+1 exactly. At k=0 there is nothing to bound. At k=1, the sole row's length divided by u is at most 2H²: immediate if t>=1, and otherwise it is H² s(1+kappa-s)/kappa with s=1/t>1, which is at most H² on its support. Thus the bound holds at all H>=1.

## The elementary endpoint inequality

For kappa>0, ell_kappa(s)=2 P(U>=s) for U uniform on [1-kappa,1+kappa]. Hence X=tU is uniform on [a,b]=[t(1-kappa), t(1+kappa)], and (*) becomes
```
((a+b)/2) E[2 frac(X)+floor(X/2)] >= floor(b)-1.
```
Write F(x)=2 frac(x)+floor(x/2) and J(x)=integral_0^x F. For a fixed k=floor(b)>=2 this is G(a,b)>=0, with
```
G=(a+b)(J(b)-J(a))-2(b-a)(k-1).
```
On each unit cell for b, G is convex in b: G_bb=2F(b)+2(a+b)>0. When a<=k, its derivative at b=k from the right is nonnegative, since (a+k)floor(k/2)>=2(k-1) for k=2 or k>=4; at k=3 use a>=1 or, if a<1, the extra J(3)-J(a)>=3. So it suffices to take b=k. When a>=k, both endpoints already lie in the same unit cell; their average F is at least floor(k/2), and t>=k proves the inequality directly.

For b=k, G is concave in a within each unit cell (G_aa=-2F(a)-2(a+b)<0), so only integer a=l needs checking. For l<k the required inequality is
```
(l+k) average_{i=l,...,k-1}(1+floor(i/2)) >= 2(k-1).
```
The average is at least (l+k+1)/4, proving it for k>=6 and also for smaller k when l>=1. For l=0 and k=2,3,4,5, the integral values J(k)=2,4,6,9 give it directly; equality is allowed. At l=k there is nothing to check in G. For kappa=0 the variable X is degenerate at t, and t F(t)>=k floor(k/2)>=k-1 directly. This establishes (*) with no finite enumeration or asymptotic error.

## Attainment and the two small regimes

For H>=1 take v=(1/H,0) and choose the second vector at height H with its horizontal phase aligning a lattice site to the left endpoint. All floor(2H²)+1 points of row 1 are primitive, plus the one direction on row zero. This gives exact attainment including threshold points.

For H<1/sqrt(2), determinants of any two vectors inside the square have magnitude <1, so at most one direction is possible and a cusp lattice attains it. For 1/sqrt(2)<=H<1, Shannon's determinant-one/hexagon argument excludes three: any pair is a basis, so a third can be signed to be their sum, and the row-coordinate hexagon then bounds the determinant by H²<1. Two are possible on the rotated square lattice, including H=1/sqrt(2).

Archive prompts: cyclic-parenthesis integer winding (4e8962df), the Hunter sawtooth floor (b88b886c), and affine sieve centers with rounding (a530bfcc). They suggested carrying the floor discontinuities explicitly and using parity to pay the rounding instead of taking a limit.
