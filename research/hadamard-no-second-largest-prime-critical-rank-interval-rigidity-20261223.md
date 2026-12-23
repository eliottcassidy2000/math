# Pass206 — missing second-largest p-primary rank and interval rigidity
Roots: capped gap wheel missing residue, Catalan signed bridge prime budget, cyclic simplex shell connectivity. Pure math, strengthens pass205.

Theorem: for any prime p>=7 and nontrivial D⊂F_p with 2<=|D|<=p-2, critical p-primary rank is either p-2 (difference set) or <=p-6. The intermediate possible odd rank p-4 NEVER occurs.

Proof: by complement symmetry reduce k<= (p-1)/2. Rank p-4 corresponds to defect polynomial P of even degree2 (pass205). On nonzero residues its values range over exactly (p-1)/2 distinct numbers, because P is a nonconstant affine function of a². But c(a) has only values 0,...,k-1, so k=(p-1)/2 and all those values occur, in particular c(b)=k-1 at some b≠0.
This means D and D+b differ by one point on each side. In the cyclic order with step b, the membership word has exactly one run of ones, since the number of run starts equals |D \ (D+b)|. Thus D is an arithmetic progression interval of length k. Scale to step1; for j=1,...,k the difference counts are k-j (k<=p/2). A degree-two polynomial equaling this linear function at k>=3 arguments must equal it identically; contradiction to being even quadratic.

More generally if c(b)=k-1 occurs, D must be such an interval, and any nonconstant defect degree d must satisfy d>=k (linear fit at k arguments with even degree) and d>=p-2k+1 (zero count on j=k,...,p-k). If d<max(k,p-2k+1), the maximum k-1 cannot occur at any nonzero difference, leaving at most k-1 values there. Hence p-1<=d(k-1), improving pass205's p-1<=dk in this whole regime. This also excludes saturation of the coarse image-size bound when k=(p-1)/d, d even>2 and d<max(k,p-2k+1).

The point is an exact directed cycle first-crossing constraint: large overlap forces one interval, whose discontinuous boundary cannot masquerade as a low-degree global polynomial. It parallels the user's 1/8 wedge and Gilbreath Young boundary distinction, without claiming a prime distribution consequence. The p5 exception is real (two consecutive offsets have rank1=p-4).
