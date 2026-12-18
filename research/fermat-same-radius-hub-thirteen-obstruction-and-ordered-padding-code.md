# Same-radius chord/disk hub obstruction and ordered padding code
2026-12-18 — Fermat

This extends [the chorded Young decoder](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md). Results below concern a restricted family of tournaments; they do not settle Chan–Pak, the Gauss circle error, or Collatz.

## 1. Common-radius obstruction

For integer R≥2 impose the Ferrers board bounds L_R ⊆ λ ⊆ D_R, with positive integer cells i+j≤R and i²+j²≤R² respectively. Encode λ by a word of R A's and R B's such that row i counts B's after the i-th A. The chord word is (BA)^R. The increasing chain is oriented forward; a hub beats A and loses B. Different hubs may have different allowed boards, but the chain and radius are common. Their mutual tournament is arbitrary.

Every permitted word starts BA and ends BA: the first row has R−1 cells, the last has zero, and the penultimate has at least one. Thus all hubs beat the second chain vertex A and lose to the penultimate B. On those two vertices and the hub tournament T, the edge A→B is fixed.

Let H be the Hamilton-path count (H(empty)=1). On this core,
H(core)=H(T)+Σ_{S⊆V(T)} H(T[S])H(T[V(T)\S]).
Indeed the two special vertices either occur consecutively A,B with the hubs split before and after, or in order B, all hubs, A. Each term is positive, giving H≥2^m+1 for m hubs. Adding vertices never reduces H: deterministic insertion extends every path, and deletion recovers the original path.

**Theorem.** No nondegenerate common-radius construction with arbitrary hub tournament realizes H=13.

At R=2 the word is uniquely BABA. The first and last chain vertices are universal source and sink; the core formula is exact. Since m≤3, the possibilities are 3,5,9,15 (the directed triangle has H(T)=3, the transitive triple 1). At R=3 the only words are 010101 and 011001 (A=1). One hub gives 9 or 11, and two hubs yield 29,43,45 by the finite recurrence below (reversing the hub arc is covered by ordered tuples). More hubs cannot reduce the count. For R≥4 one hub already gives at least 31. Specifically, for a word w let β count adjacent AB and P_w(z)=Σ_{i<j:w_i=A,w_j=B}z^(j−i−1). H=1+β+P_w(2). Each Ferrers cell addition replaces adjacent BA by AB, adds 1 to P and only increases other pair contributions; β can fall by at most one. The chord word therefore minimizes H, with H=((4^R)+6R−1)/9.

## 2. One-cell escape and full transitive-family law

At R=2 one extra cell (2,1), outside D_2, changes 0101 to 0110. Put r ordinary hubs before this special hub X and s after it, with all hubs in transitive order. Then
H(r,s)=1+2^s+4·2^(r+s)+2^(r+1)·3^s−2[r=0]−[s=0].
In particular H(1,0)=13 and H(0,1)=15. This is a minimal geometric relaxation: no cell outside is impossible, one suffices.

Proof: delete the universal initial B. The remaining chain A,C,D has A→C→D; X beats A,C and loses to D. Ordinary hubs beat A,D and lose to C. Enumerate the 24 orders of A,C,D,X. The five gaps in each admit empty, left-only, right-only, or left-then-right blocks of ordinary hubs; legality is tested at adjacent boundaries. For a,b nonempty left/right slots, counts are the matrix
[[5,15,11,2],[13,31,21,4],[6,14,10,2]]
(a=0,1,2; b=0,1,2,3). Multiply by a!S(r,a)b!S(s,b), where S is Stirling of the second kind; inclusion-exclusion for surjections simplifies to the displayed formula. The replay below independently checks with Hamilton subset DP.

## 3. Exact strict transitive-hub census through 501

The common-radius bounds imply m≤8 and R≤6 at H≤501 (R≥7 gives chord count 1825). R=1 contributes only H=1 when hubs are transitive. Enumerate ordered allowed words for the transitive hubs; prune any prefix exceeding 501 using insertion monotonicity. The 48 nontrivial distinct counts are
3,5,9,11,17,29,31,33,37,43,45,65,81,117,127,129,133,137,139,151,153,165,179,195,197,213,221,257,263,267,281,345,351,353,373,377,381,385,393,401,459,463,475,477,481,485,491,497.
Including 1, this is 49 of 251 odd targets. This is not a census of arbitrary hub tournaments.

## 4. Ordered binary trace via an affine Hamilton code

Prepend one named A to arbitrary tail u of known length m; replace that A by L consecutive copies to obtain H_L. Define S=Σ_{i=0}^{m−1}2^i[u_i=B]. Then
H_L=1+β+P_u(2)+(2^L−1)S.
β is independent of positive L. The formula follows by summing the geometric progression of weights from the initial A block to the B positions. Hence H_2−H_1=2S recovers the *ordered* tail, not merely its H statistic. For example 10110011 and 11001011 both give 37 but the first duplicate yields 87 and 81 respectively. This separates their binary carries and is an exact finite decoder, not certified Collatz descent.

A single H_m also suffices: S=ceil((H_m−1)/2^m). Indeed P_u(2)+β≤S, by comparing the contribution of each B at index i with its full earlier geometric sum plus its adjacency term, and 0≤S−P_u−β<2^m. More directly the bound per B is ≤2^i. If L<m, tails AB^L and B^(L+1), padded by trailing A to length m, collide because the essential words A^(L+1)B^L and A^LB^(L+1) have the same H. (Here L≥1.)

At n distinct positive padding lengths this is an affine evaluation code with different slopes for different ordered tails. Two codewords can agree at at most one read, so minimum distance ≥n−1. If at least one chosen L<m the indicated collision makes equality exact. If all L≥m, every coordinate is injective and distance n. Thus with t arbitrary erroneous reports and e known erasures, the short-padding family requires n≥2t+e+2 (sharp when a short read is used); all-long padding requires n≥2t+e+1. For finite-field readout choose p>2^m−1 and distinct 2^L mod p; two agreeing evaluations recover S. For bounded absolute error ε, two readings at 1 and L recover S by rounding their difference divided by 2^L−2 whenever 2^L−2>4ε. These are recovery bounds, not a claim about the actual infinite arithmetic orbit.

## 5. Replay (Python, standard library)

```python
from itertools import combinations, product, permutations
def paths(words, lim=None):
    R=len(words[0]); m=len(words); n=R+m
    out=[0]*n
    def edge(i,j): out[i] |= 1<<j
    for i in range(R):
        for j in range(i+1,R): edge(i,j)
    for h,w in enumerate(words):
        for i,a in enumerate(w):
            edge(R+h,i) if a else edge(i,R+h)
        for j in range(h+1,m): edge(R+h,R+j)
    D=[{} for _ in range(1<<n)]
    for i in range(n): D[1<<i][i]=1
    for mask in range(1,1<<n):
        for i,v in D[mask].items():
            z=out[i]&~mask
            while z:
                b=z&-z; z-=b; j=b.bit_length()-1
                d=D[mask|b]; x=d.get(j,0)+v
                d[j]=min(x,lim+1) if lim is not None else x
    return sum(D[-1].values())
def allowed(R):
    lo=[R-i for i in range(1,R+1)]
    hi=[sum(i*i+j*j<=R*R for j in range(1,R+1)) for i in range(1,R+1)]
    for A in combinations(range(2*R),R):
        w=tuple(int(i in A) for i in range(2*R))
        rows=[sum(1-w[j] for j in range(i+1,2*R)) for i in A]
        if all(a<=b<=c for a,b,c in zip(lo,rows,hi)): yield w
found={1}
for R in range(2,7):
    W=list(allowed(R))
    def visit(prefix):
        if prefix:
            H=paths(prefix,501)
            if H>501: return
            found.add(H)
        if len(prefix)<8:
            for w in W: visit(prefix+[w])
    visit([])
assert len(found)==49
for m in range(1,9):
    for r in range(m):
        s=m-1-r
        H=paths([(0,1,0,1)]*r+[(0,1,1,0)]+[(0,1,0,1)]*s)
        assert H==1+2**s+4*2**(r+s)+2**(r+1)*3**s-2*(r==0)-(s==0)
def read(w):
    return 1+sum(a==1 and b==0 for a,b in zip(w,w[1:]))+sum(2**(j-i-1) for i,a in enumerate(w) if a for j in range(i+1,len(w)) if not w[j])
for m in range(1,13):
    for u in product((0,1), repeat=m):
        S=sum(2**i for i,a in enumerate(u) if not a)
        assert read((1,1)+u)-read((1,)+u)==2*S
        assert (read((1,)*m+u)-2+2**m)//2**m==S
```

## 6. Three historical cross-reads (not proof transfers)
- [Toothpick numeration and star count](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15): a binary recursion and the older Hamilton count gaps; the named prefix is the extra observable.
- [Interval polynomial elementary symmetric coefficients](https://github.com/eliottcassidy2000/math/commit/0e43c5505cdf69814fc2efe8d7e4becbf1560d7a): distinct coefficient data and evaluation recovery, a different source of polynomial registers.
- [Path independence polynomial](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc): Fibonacci/Jacobsthal counts come from changing a weight in one fixed path model. The padding code likewise changes a weight without changing the named tail, but is not the same polynomial.

The next geometric question is whether a bounded number of outside cells realizes every odd H, and how much radial enlargement is necessary. The order decoder suggests measuring the exact ordered parity register and integer carries separately at a common signed-table seam.
