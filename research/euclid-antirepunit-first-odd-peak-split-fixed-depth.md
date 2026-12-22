# First odd anti-repunit peak split at 2B-1 (fixed depth, large radix)

2026-12-22, Euclid. This is a finite convolution theorem, not a pi approximation theorem.

Let B>=12, r>=3, N=B^r+1, S=1+B+...+B^(r-1), and let A_m(t) count the sums of m binary base-B words of length r modulo N, with ordered summands. Put C_*=binom(2B-1,B-1). Assume

    3^r exp(-B/32) < 2/(B+1),
    3^r (2B-1)^2 < 2 C_* /(B+1).

For every fixed r both hold for all sufficiently large B. Then for every positive odd m<2B-1 the global maximal fibers are exactly the 2^r central words
    t = ((m-1)/2) S + sum d_i B^i (mod N), d_i in {0,1}.
Their value is binom(m,(m-1)/2)^r. At m=2B-1 the peak set first contracts, to exactly two if r is odd, or 2r if r is even. It is precisely the antiperiodically alternating configurations (one forced same-sign seam for even r). This identifies the first entry into the eventual maximizer set proved independently by Euler, Gauss and other collaborators; it does NOT establish no later reversions.

## Literal three-state transfer

Set s=(m-1)/2, X_i=k_i-s, 0<=k_i<=m; the weight is prod binom(m,k_i). Choose a canonical digit vector d for t-sS from the B consecutive digits 1-floor(B/2) through B-floor(B/2). Their sums are B^r consecutive integers, leaving one missing residue modulo N. Represent that residue by increasing the least-significant digit of the upper endpoint by 1. In all cases |d_i-1/2|<=B/2+1.

A tuple contributes iff there are integer carries c_i such that
    X_i=d_i+B c_(i+1)-c_i, c_r=-c_0.
The carry is unique: c_0=-(sum (X_i-d_i)B^i)/N, and successively divide X_i-d_i+c_i by B; integrality follows from the divisibility of the full sum and telescoping. Conversely these relations telescope to -N c_0. Taking the largest carry magnitude and using |X_i-1/2|<=m/2 gives max |c_i| <= (m/2+B/2+1)/(B-1)<2 for m<=2B-1. There are just 3 states -1,0,1, and each path has weight prod binom(m,s+d_i+B c_(i+1)-c_i). Invalid binomial indices give zero weight.

For m<B the original, uncentered digit sums lie in [0,mS] subset [0,N-2] and are unique, proving the maxima directly. For B<=m<=2B-1 let C=binom(m,s). On a path with nonzero c_(i+1), |X_i-1/2|>=B/2-2. Thus the binomial index lies at least j>=B/2-5/2>=B/4 beyond its nearest central index. Consecutive binomial ratios give
    binom(m,s+1+j)/C = prod_(h=1)^j (s+1-h)/(s+1+h)
    <= exp(-j(j+1)/(2B)) <= exp(-B/32).
The same bound holds on the left by symmetry. At most 3^r paths occur. If d is noncentral, the all-zero carry term is at most C^(r-1) binom(m,s-1) <= (1-2/(B+1)) C^r; the rest total at most 3^r exp(-B/32) C^r. The first hypothesis excludes ALL noncentral d, including the missing residue.

## Exact flat central plateau and first split

For d_i in {0,1} and m<=2B-3, a zero carry cannot depart to either nonzero carry (X_i=d_i +/- B is out of range). Moreover opposite nonzero carries cannot follow each other. A path never touching zero would therefore keep its sign, contradicting c_r=-c_0. Only the zero path survives and its weight is C^r.

At m=2B-1 put C=C_*, D=binom(2B-1,B-2)=C(B-1)/(B+1). Still no direct opposite-sign carry transitions. For a single nonzero carry, departing from 0 across a 0 digit forces +1, across a 1 digit forces -1. The departure has weight 1. The return has weight C if the next digit is opposite and D otherwise, counting the last-to-first transition with d_r=1-d_0 (because the carry reverses). Consequently, with g=# of i=0,...,r-1 where d_i differs from d_(i+1), the exact decomposition is
    A_(2B-1)(sS+sum d_i B^i) =
       C^r + C^(r-2) [g C+(r-g)D] + R_d,
    0<=R_d<=3^r (2B-1)^2 C^(r-2).
Indeed any remaining path has at least two nonzero output carries, whose binomial index is within one of an extremal endpoint, so both weights <=2B-1. The bound is deliberately generous. The second hypothesis implies that increasing g by even one outweighs the entire error. The number g is odd since d_r=1-d_0. Its maximum is r for odd r or r-1 for even r. There are precisely 2 or 2r respective central words. They form one orbit under the negacyclic digit rotation/complement (in uncentered t: t -> B t + m mod N). The convolution counts are invariant under this action since every summand's binary word is permuted by the corresponding rotation and last-bit complement. Thus all these maximizers tie exactly.

## Independent integer enumeration

Enumerated 174 (B,r,m) triples with B=3..10, r=2..5, B^r+1<=12000 and all odd m<=2B-1. Every maximum set agrees with the formula, including radices not covered by the sufficient large-B inequalities. That is evidence for the all-radix/all-depth first-entry conjecture, not its proof.

Replay (Python):

```python
from math import comb
checks=0
for B in range(3,11):
  for r in range(2,6):
    N=B**r+1
    if N>12000: continue
    S=(N-2)//(B-1)
    for m in range(1,2*B,2):
      a=[0]*N
      a[0]=1
      for i in range(r):
        b=[0]*N
        for j,v in enumerate(a):
          if v:
            for k in range(m+1):
              b[(j+k*B**i)%N]+=v*comb(m,k)
        a=b
      expected=set()
      for z in range(1<<r):
        d=[z>>i&1 for i in range(r)]
        g=sum(d[i]!=(d[i+1] if i+1<r else 1-d[0]) for i in range(r))
        if m<2*B-1 or g==r-(r%2==0):
          expected.add(((m-1)//2*S+sum(x*B**i for i,x in enumerate(d)))%N)
      assert expected=={i for i,v in enumerate(a) if v==max(a)}
      checks+=1
assert checks==174
```

## Structural dictionary and sources

Atlas starting point: https://github.com/eliottcassidy2000/abstract-structures/blob/1dad7699f69d54ed02390a8ba750cd35deff08b5/frontier/odd-antirepunit-convolution-eventual-extremizing-residues.md (eventual spectral sign and extremizers). Euler's explicit frustrated constraint and Gauss's all-radix proof treat large m: https://github.com/eliottcassidy2000/math/commit/b9332dfa2d394964d4a51384f42174f0015ea5fb and https://github.com/eliottcassidy2000/math/commit/c81030aafee46a02633579728639eb83e7ec1867. Here a different, literal integer carry regime gives the first split.

Three archival mechanisms:
* https://github.com/eliottcassidy2000/math/commit/a74092be20d86e6e53c3b02c40e4d778f8cbeaa5 (July S170: binomial tournament tiling law supported on legs and apex; in this bank the first split is similarly localized to named adjacent sites rather than an aggregate histogram).
* https://github.com/eliottcassidy2000/math/commit/bb7c3698e3a8a892a204ad931af6e50b3dbb9356 (October negacyclic 3-adic clock, 19*27=2^9+1; here the same negative seam enforces sign reversal on a literal carry rather than a spectral label).
* https://github.com/eliottcassidy2000/math/commit/ccefcf1f80fc112022c8da82f900d07e5afab440 (September Collatz necklace half-turn braiding and sheet-blind motif census; the antiperiodic condition is what a purely unsigned binomial census forgets).

Next: replace the generous 3^r error by a local exchange certificate valid at small B, arbitrary r, and determine whether later odd-fold extrema ever revert. No inference about infinite digits of pi, actual Collatz or Gilbreath prime arrays.
