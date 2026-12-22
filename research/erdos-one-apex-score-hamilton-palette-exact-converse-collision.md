# One-apex score/Hamilton/palette: exact converse-only ambiguity and the binary carry exception

2026-12-22. Extend Gauss's [single moving seam theorem](https://github.com/eliottcassidy2000/math/commit/a917bb1cd1ecd6ec7b4b7f72065b7c3677de52d0) and the [opposite Hamilton/palette staircase](https://github.com/eliottcassidy2000/math/commit/aab2f967d96a738ba6d26b611216dc4e9076dce5). We give an exact all-size classification of Hamilton ties within anonymous score fibers, and prove the joint score/H/F register determines every marked strong one-apex chart up to converse.

## Statement

A marked one-apex word b of length m has increasing transitive chain and b1=1,bm=0. H is its Hamilton path count, F the unordered partition count into two transitive shores. The anonymous score multiset, H, and F together distinguish all such words EXCEPT pairs of exact reverse-complements. A pair of distinct reverse-complements shares the score multiset and hence all three reads iff it has the form

    A 0^r revcomp(A)  and  A 1^r revcomp(A),

where A starts with 1, |A|=p>=1, r=m-2p>=1. In particular the number of paired collisions is exactly

    2^floor((m-1)/2) - 1,

and the number of distinct joint signatures is 2^(m-2)-2^floor((m-1)/2)+1 for m>=2. These are marked-chart counts, not A000568 or counts of unrooted isomorphism classes.

For m>=5, the only *nonconverse* score/H ties are when m is odd >=7, p=(m-1)/2, and r=1, with the short binary suffix carry described below. There are exactly 2^((m-5)/2) such pairs; F separates every one. At m=4 two extra adjacent H ties occur in the three-word flat fiber but F still separates them. At m=2,3 the conclusions follow from the one or two strong words directly.

## 1. Analytic score/H classification

By the established score threshold identity, any two distinct charts sharing scores, with apex outdegree p<q, have the form

    A 0^r B,   A 1^r B,
    r=q-p,  |A|=m-q, |B|=p.

Both A and B are nonempty, A begins 1, B ends 0. Write C=revcomp(B), so C begins 1. Since the original word has p ones and |B|=p, the number of ones in A equals the number of zeros in B, i.e. A and C have equal popcounts.

Interpret A and C as ordinary binary integers L,R, most significant bit first (no leading zeros). From Gauss's H formula

    H(b)=2+#adjacent01+sum_{j<i, b_j=1,b_i=0} 2^(i-j-1),

flipping the middle block removes (2^r−1)L inversions from A to the block and adds (2^r−1)R inversions from the block to B. The adjacency change is 1[A_last=0]−1[B_first=1]=(R mod2)−(L mod2). Therefore

    Delta H = (2^r−1)(R−L) + (R mod2)−(L mod2).

For r>=2, equality implies R=L. For r=1, the other possibilities are R=L+1 with L odd and R even, or its reverse. Equality of popcounts in the latter cases forces exactly ONE trailing 1 in the lower integer: incrementing it removes k trailing ones and introduces one, so k=1. Unless the lower number is the one-bit integer 1, their words have identical lengths and differ only by terminal 01 -> 10. In that case |A|=|C|=p, m=2p+1, p>=3 and there are 2^(p-3) prefixes of length p-2 starting with one for each orientation, or 2^(p-2) pairs total. (The one-bit 1 versus 10 exception gives m=4.)

When L=R the non-leading-zero binary expansion is unique, so A=C, q=m-p, and the two charts are exact reverse-complements. Conversely each such pair has equal scores by the score identity, and preserves H and F under real tournament converse. Counting all A of lengths p=1,...,floor((m-1)/2) gives the displayed pair count. No further same-score reverse-complement pairs exist since a converse has p+q=m unless p=q, in which case the score threshold identity forces identical words.

## 2. F separates precisely the residual binary carry ties

For any binary word W (not necessarily a strong chart), put

    P(W)=sum over its zeros of 2^(zeros_before+ones_after),
    Q(W)=sum over its ones of 2^(zeros_before+ones_after),
    f(W)=2^ones(W)+P(W).

For strong charts f=F. Along a word, the integer exponent starts at ones(W) and changes by +1 across 0, -1 across 1. Telescoping powers of two gives 2^zeros(W)-2^ones(W)=P(W)-Q(W), hence

    f(W)=2^zeros(W)+Q(W).

Also P(B)=Q(C) for C=revcomp(B). Put alpha=zeros(A), beta=zeros(C)=ones(B), and a=ones(A)=ones(C). Directly regroup the formula for F when changing the block: terms for zeros of A and the initial 2^p term are multiplied by 2^r, terms for zeros of B are divided by 2^r, and the r zeros in the block contribute (2^r−1)2^(alpha+beta) only before the flip. Thus

    Delta F = (2^r−1) [ 2^beta f(A) − 2^alpha f(C) ].

If A=C it vanishes as expected. For the nonconverse H ties and m>=5, alpha=beta since A,C have equal lengths/popcounts. They differ by the terminal adjacent swap 01 -> 10. Under this swap f strictly decreases: the moved zero's term is halved, everything else unchanged (valid for arbitrary binary words). Hence f(A)≠f(C), and Delta F≠0. In the exceptional words A=1,C=10, the bracket is 2*2−3=1, also nonzero, with reversed sign for the reverse case. This proves the all-size converse-only result. Note the three signatures really need separate treatment; H alone is not injective even modulo converse at odd chain lengths >=7.

## 3. Exact finite check

Enumerated all strong words through m=20 using incremental inversion/zero-height formulas and score sorting: zero nonconverse joint collisions. Independent enumeration of all score/H pairs through m=17 gave:
```
m  converse ties  nonconverse ties
4       1               2
5       3               0
6       3               0
7       7               2
8       7               0
9      15               4
10     15               0
11     31               8
12     31               0
13     63              16
14     63               0
15    127              32
16    127               0
17    255              64
```
Every nonconverse pair had different F. These checks are an independent replay of the formulas, not the basis of the all-size proof.

## Archive roots

- [May S1 interleaved staircase pair-sum score recovery](https://github.com/eliottcassidy2000/math/commit/1038f495ca33ed0db1723e4d891c3cbdbbc130fd) derives bits from a named score staircase; here anonymous scores leave a one-block seam, and the H/F pair recovers it apart from genuine converse.
- [March complement-versus-tiling audit MISTAKE-031](https://github.com/eliottcassidy2000/math/commit/62d619cd9924180e49031fbb4fcfa8504ca08e4f) warns that complementing visible bits is not the converse of the whole tournament. Here reversing the chain order AND complementing the apex word is necessary.
- [March S61 exact H=111 complement fibers](https://github.com/eliottcassidy2000/math/commit/207a6160bdf90e8bbce43a092cd8f57739631803) distinguishes equal Hamilton values, actual isomorphism and complement. Here the exact residual H ties come from a binary carry rather than an unmarked complement assumption.

This is a precise information budget for one-apex charts, not unrestricted tournament reconstruction, Chan–Pak coverage, or an Erdős proof.
