# Every erasure threshold of the dyadic comparison tensor

The [dyadic comparison-bank identification](https://github.com/eliottcassidy2000/math/commit/e7422384a05da2e93b13b468c44b100415d8bac4) realizes the parity forms as the n-fold tensor of the ternary [3,2] binary line code C₁={(x,y,x+y)}. The [small response weights](https://github.com/eliottcassidy2000/abstract-structures/commit/4a1fe3e44d3c8134414a5d259607adf5fc736547) classify individual codewords. Here we count simultaneous ambiguity, i.e. supports of r-dimensional response subspaces.

**Theorem.** Let d=2^n be the source dimension and let s₂(i) count the binary ones of i. The smallest number of erased parity cells that can leave r independent source bits unknown is
```
d_r(C_n) = sum_(0<=i<r) 2^(n−s₂(i)),    1<=r<=d.
```
In particular at depth 16, the first four erasure thresholds are **16,24,32,36**. The threshold for three missing dimensions is different from the third nonzero *individual* response weight (28). One optimal choice of erased sets can be nested over every r. This concerns parity-source reconstruction, not the integer comparison signs.

## Three projections and an attainable lower bound

Write C_n as three blocks (u,v,u+v) with u,v∈C_(n−1). For an r-dimensional subspace of pairs let a≤b≤c be the dimensions of the three projected block subspaces in sorted order. Any two projections together are injective, so a+b≥r. The union of supports has size at least
```
d_a(C_(n−1)) + d_b(C_(n−1)) + d_c(C_(n−1))
  >= d_(r−b)(C_(n−1)) + 2 d_b(C_(n−1)).
```
Here b≤r, and if r−b>b that b is infeasible. Conversely if there is a flag of optimal-support subspaces in C_(n−1), choose A⊆B of dimensions r−b and b, take A×B, and then the third projection is B. Thus the bound for that split is attained. It remains to show that b=ceil(r/2) is optimal; making that balanced choice at every r preserves a nested flag.

## Bilateral binary digit inequality

Put f(x)=sum_(0<=j<x) 2^(−s₂(j)) and I(x,h)=f(x+h)−f(x). For x≥h≥0,
```
I(x,h) <= f(h)/2.
```
The cases h=0 and h=1 are immediate. For larger h, split even and odd summands, using w(2j)=w(j) and w(2j+1)=w(j)/2. Write x=2a or 2a+1 and h=2b or 2b+1.
- Even/even: I(x,h)=3I(a,b)/2.
- Odd/even: I(x,h)=I(a,b)/2+I(a+1,b); here a≥b.
- Even/odd: I(x,h)=I(a,b+1)+I(a,b)/2; here a≥b+1.
- Odd/odd with x>h: I(x,h)=I(a,b+1)/2+I(a+1,b), and a≥b+1. The inducted upper bound f(b+1)/4+f(b)/2 is at most f(b+1)/2+f(b)/4=f(h)/2.
If x=h in the odd/odd case the assertion is equality by f(2h)=3f(h)/2. This proves the interval inequality by induction; the other three cases compare to f(2b)=3f(b)/2 and f(2b+1)=f(b+1)+f(b)/2 directly.

Thus f(a)+2f(b)≥2f(a+b) for a≤b, with equality at a=floor(r/2), b=ceil(r/2). Applying the earlier three-projection bound and inductively scaling f by 2^(n−1) proves the formula. For the flag, start with the 0- and 1-dimensional subspaces at n=0, then recursively choose the product of the two balanced members at every r; each factor dimension is nondecreasing, so these products form a flag.

## Reconstruction meaning

A set of missing cells leaves an r-dimensional ambiguity exactly when the response code contains an r-dimensional subspace supported entirely on that set. The formula is therefore the sharp threshold for simultaneous ambiguity. The result is a tensor support theorem rather than an interpretation of the missing signs as a group orbit or as actual prime-gap edits.

## Projective lines over other alphabets

The same proof gives a short direct special case of the classical [generalized-weight theory of product codes](https://www.sciencedirect.com/science/article/pii/S0166218X02004493). For the projective-line code over a field of order Q, the Q+1 block reads index the distinct directions u+αv and v. Any pair is injective, and choosing nested A⊆B repeats B in all Q nonexceptional blocks. Replace 1/2 in the interval proof by 1/Q: the odd/odd comparison is now (1/Q)^2 f(b+1)+(1/Q) f(b)≤(1/Q) f(b+1)+(1/Q)^2 f(b), and the others still follow by splitting parity. The generalized weights of its n-fold tensor are therefore `sum_(i<r) Q^(n−s₂(i))`. For Q=3,n=2 they are 9,12,15,16. This is an alphabet comparison for projective-line codes; the Gilbreath sign-bank interpretation here is specifically binary.