# Proof-preserving repair of the Zero-Regiment Collatz projection

2026-12-23. **Proved:** exact handoff inequality without the long-horizon capacity assumption; odd projected-branch coalescence is a countable, controllable two-coordinate automaton; finite-exact first-hit and reverse-ancestor census. **Not proved:** every classical trajectory descends.

## 1. What the linked source supplies

James Dean's [architecture](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ARCHITECTURE.md) and [pure Nat interface](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean#L123-L150) separate a strictly contracting projected map from the missing classical odd-descent premise. Its [projected operator](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentZRSpaceBridge.lean#L32-L54) replaces the ascending odd branch at n≡3 mod4 by (n−1)/2. This is an actual change of transition. At n=9 the witness interval in [TwinHeadLockSync](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentScrewState.lean#L210-L249) is already empty: k>=4 requires 2^k*9>=2*3^k, false at k=4 and all later k. The [combined capacity premise](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentCombined.lean#L279-L310) is false for every fixed n>7 as k tends to infinity. We use the good exact affine/streak identities, but replace both problematic steps below rather than assuming them.

For accelerated odd T(x)=oddpart(3x+1), let n=2^m q−1, q odd, m=v2(n+1). A full trailing-ones block has m accelerated steps and ends at y=(3^m q−1)/2^w with w=v2(3^m q−1)>=1. Put D=2^(m+w)−3^m. Then
 y−n = ((2^w−1)−Dq)/2^w.
The difference Dq is congruent 2^w−1 modulo 2^(w+1). Therefore **D>0 automatically implies y<=n**, with equality iff Dq=2^w−1; D<0 implies strict ascent. There is no separate bound on q, no approximation, and no appeal to an unproved single-block cycle exclusion. In the even coordinate u=n+1 the exact block map is u'=3^m u/2^(m+w)+1−2^(−w). At the first crossing of the cumulative block slopes below 1, every suffix product is <=1, so the accumulated additive correction is less than the number of completed blocks. This is the right named overlap budget.

A more general replacement for the exponential capacity cap is the following distinct-height bound. Suppose x_i=T^i(n) are odd, nonrepeating and x_i>=n for 0<=i<k. From the exact product,
 x_k/n = 3^k / 2^S * product_{i<k}(1+1/(3x_i)).
For i>=1, x_i is coprime to 6. Therefore the product is at most the exact product P(n,k) over n followed by the k−1 least distinct integers >=n that are coprime to 6 and different from n. If 2^S > 3^k P(n,k), an earlier descent, a repeated orbit, or x_k<n must occur. The estimate holds for any nonrepeating prefix. Indeed, splitting into the 1,5 mod6 lanes gives
 log P(n,k) <= 1/n + (1/9) log(1+3(k−1)/n).
This is a logarithmic, not linear-in-k, correction to the valuation threshold. For any larger marked odd-wheel atlas, replace each lane by its actual spacing and multiplicity; count distinct heights, not independent marginal shadows.

The source's [worked 27 trace](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/16_UNCONDITIONAL_COLLATZ_CLOSURE.md#section-3-worked-screw-steering-trace-x_0--27) cannot meet its stated k=41 capacity. Exact ordinary accelerated replay gives first descent at k=37, x_k=23, S=59 (at k=41 it is already 1, S=70). For k=37, the exact least-height product above is 1.209741962... while 2^59/3^37=1.280216203..., with strict inequality by integer cross multiplication. Thus the repaired cost certifies the real first-descent window, without the false log-height cap.

## 2. Coalescence rather than replacing the ascending edge

Use the shortcut map T(x)=x/2 if even, (3x+1)/2 if odd. On an ascending odd root n=2u+1, u odd, the projected move is n -> u. Instead of pretending it is an actual edge, certify that n and its smaller root u have a common actual descendant. Align one initial shortcut step on n:
 X_i=T^(i+1)(2u+1), Y_i=T^i(u).
Keep the exact relative affine overlap
 A X_i−B Y_i=C, A=3^max(−d,0), B=3^max(d,0),
where d is the difference of the two odd counts. Initially (d,C)=(1,2), since X_0=3u+2. For a Y parity bit f, the X parity e=f XOR (C mod2). Let
 d'=d+e−f,
 t=max(−d',0)+e−max(−d,0).
Then t∈{0,1}, and the full overlap update is
 C'=[3^t C + 3^max(−d',0)e − 3^max(d',0)f]/2.
This is exact because A'3^e=3^t A and B'3^f=3^t B. The only accepting state is (0,0); it certifies literal coalescence uniformly over the corresponding dyadic cylinder. Each next f is a free address bit by the standard parity-cylinder bijection, with f_0=1 here. This gives a deterministic two-edge metagraph; equal states are merged, not just equal residues or aggregate sums.

The first simple join family agrees with the block formula. Write u=2^m q−1. If v2(3^m q−1)=1, then the handoff H(2u+1) equals T_acc(H(u)), where T_acc is the odd-to-odd accelerated map, so the projected edge is sound as a common-descendant certificate. It occurs for half the odd q in every trailing-ones cylinder. The full affine automaton detects substantially more.

### Exact controllability theorem

From every overlap state (d,C), some finite parity word reaches (0,0).
- For C nonzero even, select f=0 (then e=0), halving C without moving d until odd. If C=0,d!=0, select f=e=1 to obtain nonzero C=(A−B)/2.
- At odd C, choose f=1 if d>0, f=0 if d<0; this moves d one unit toward 0. Repeat halving and steering until d=0.
- At d=0 and odd C>1, if C≡3 mod4 use f=(0,1) to return to d=0 with C'=(3C−1)/4<C; if C≡1 mod4 use f=(1,0), yielding (3C+1)/4<C. Even C halves. The remaining C=1 is killed by f=(0,0,1). Negative C is obtained by swapping X,Y (which negates d,C and exchanges their branch symbols).
This proves finite steering from any state. Consequently the relative coalescence cylinders form an **open dense** subset of the odd 2-adics. In particular every finite prefix can be extended to a successful join, and infinitely many positive integer u realize each extension. This is not universal classical coalescence: a given integer has a fixed continuation, not a chosen one. Compactness or Baire category alone cannot replace that continuation.

The minus rail T_-(x)=(3x−1)/2 for odd x, halving for even x, has the same automaton after C -> -C and replaces 2u+1 by 2u−1. Thus the full finite first-hit density is shared by the positive and reflected negative Collatz models, not their global endpoints.

## 3. Exact finite densities

The dynamic program counts first visits to (0,0), preserves both edges, and excludes already absorbed histories. Independent direct residue replay through length22 agrees. At length33 there are 2,214,520 distinct unabsorbed overlap states, and 2,486,252,054 of the 2^32 odd-u parity cylinders have certified coalescence, density 0.578875666. No raw trajectory simulations of 2^32 starts are required.

|length|first-hit cylinders of this length|cumulative accepted at this length|
|--:|--:|--:|
|1|0|0|
|2|0|0|
|3|1|1|
|4|1|3|
|5|1|7|
|6|1|15|
|7|1|31|
|8|1|63|
|9|2|128|
|10|4|260|
|11|7|527|
|12|13|1067|
|13|23|2157|
|14|40|4354|
|15|71|8779|
|16|127|17685|
|17|232|35602|
|18|426|71630|
|19|788|144048|
|20|1469|289565|
|21|2756|581886|
|22|5201|1168973|
|23|9879|2347825|
|24|18862|4714512|
|25|36128|9465152|
|26|69398|18999702|
|27|133607|38133011|
|28|257805|76523827|
|29|498335|153545989|
|30|964805|308056783|
|31|1870574|617984140|
|32|3630574|1239598854|
|33|7054346|2486252054|

Combine with a complementary ternary certificate. Every odd n with a smaller positive odd inverse ancestor is safe for strong induction. Reverse word a_1,...,a_k (each >=1), cumulative S, gives x=(2^S n−C)/3^k, C' = 2^a C +3^j at depth j. For 2^S<3^k, the exact congruence n≡C*2^(−S) mod3^k guarantees a positive smaller ancestor for every odd n>1 in that class. Prefix divisibility follows by reducing the final equation modulo lower powers of3. The final positive odd preimages are exact accelerated edges because the numerator after each division is odd. Deduplicate all classes already covered at a shorter reverse depth. The depth16 census is:

|depth|largest S|words|new residues|covered residues at this scale|
|--:|--:|--:|--:|--:|
|1|1|1|1|1|
|2|3|3|1|4|
|3|4|4|0|12|
|4|6|15|1|37|
|5|7|21|0|111|
|6|9|84|2|335|
|7|11|330|8|1013|
|8|12|495|0|3039|
|9|14|2002|28|9145|
|10|15|3003|0|27435|
|11|17|12376|124|82429|
|12|19|50388|602|247889|
|13|20|77520|0|743667|
|14|22|319770|2498|2233499|
|15|23|490314|0|6700497|
|16|25|2042975|12319|20113810|

There are 20,113,810 covered residue classes modulo 3^16=43,046,721. These classes are independent of the dyadic coalescence classes by CRT. Contractive n≡1 mod4 is automatic; among n≡3 mod4, translate the odd-u join classes by n=2u+1 and take the union with the reverse certificate. The resulting rigorously certified fraction of odd roots with either strict descent or a common-descendant smaller root is at least
164144706060471685 / 184884258895036416
= **0.8878241286818305**.
This is the density of these particular bounded certificate families, not a claim to improve the best classical stopping-time density theorem, and not an assertion that the remaining roots are counterexamples. The same CRT register also separates named dyadic information from ternary inverse-branch multiplicities.

## 4. Reproducible exact core (Python)
```python
from collections import defaultdict

def dyad(L):
    states={(1,2):1}; accepted=0; rows=[]
    for l in range(1,L+1):
        nxt=defaultdict(int); first=0
        for (d,c),weight in states.items():
            for f in ([1] if l==1 else [0,1]):
                e=f^(c&1); dp=d+e-f
                t=max(-dp,0)+e-max(-d,0)
                cp=(3**t*c+3**max(-dp,0)*e-3**max(dp,0)*f)//2
                if (dp,cp)==(0,0): first+=weight
                else: nxt[dp,cp]+=weight
        accepted=2*accepted+first
        states=nxt
        rows.append((l,first,accepted,len(states)))
    return rows
assert dyad(33)[-1]==(33,7054346,2486252054,2214520)

def reverse(K):
    first=[set()]; covered=0; rows=[]
    for k in range(1,K+1):
        m=3**k; smax=0
        while 2**(smax+1)<m: smax+=1
        inv=[pow(2,-s,m) for s in range(smax+1)]
        layer=set(); words=0
        def visit(i,S,C):
            nonlocal words
            if i==k:
                words+=1
                n=C*inv[S]%m
                if not any(n%3**j in first[j] for j in range(1,k)):
                    layer.add(n)
                return
            for a in range(1,smax-S-(k-i-1)+1):
                visit(i+1,S+a,(2**a*C+3**i)%m)
        visit(0,0,0)
        first.append(layer);covered=3*covered+len(layer)
        rows.append((k,smax,words,len(layer),covered))
    return rows
assert reverse(16)[-1]==(16,25,2042975,12319,20113810)
```

## 5. Archive synthesis and next proof targets

- [Exact first-entry times in a specified Collatz parity cylinder](https://github.com/eliottcassidy2000/math/commit/43cee5b731a84e62169d9dbeaeb3bed7b2abd38c): preserves the named address. A first hit is not an eventual-label assertion.
- [Nilpotent finite-section Syracuse transfer](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): its rank collapse shows why projected finite residues alone should not replace the relative affine offset C.
- [Prime-depth migration in signed odd-table charts](https://github.com/eliottcassidy2000/math/commit/b5d5f65d564df51f95324674ae261d5570e7cf79): orientation and the prime-side charge are distinct. The dyadic forward and ternary reverse certificates meet by exact CRT instead of counting their favorable residues twice.

Other directions: (i) tournament metagraph tilings act as words in named parity edges and their connector types, with quotient states exactly (d,C); (ii) Gilbreath absolute differences also have a first-hit boundary, but signed difference plus the actual offset are necessary to distinguish a later merger from first cooling; (iii) the prime/Archimedean comparison for an absolute shtuka would likewise need to retain the overlap correction and distinct-point height budget. These are proposed structural transfers, not proofs of those problems.

The next hard question is whether all integer-root deterministic parity tapes hit the overlap accepting set or a smaller reverse root. Control is proved, while inevitability along the *given* tape remains open.
