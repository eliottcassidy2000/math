# Every bare-tower automorphism has an automatic dyadic boundary action

In the infinite one-vertex Rule 30 tournament, every automorphism f induces a unique homeomorphism g of the dyadic clock space Z_2. The assignment is a faithful group action. In particular all automorphisms are uniformly dyadically continuous at infinity in the chronological labels: for every r there are ell,N such that

    i,j >= N and i = j mod 2^ell  imply  f(i) = f(j) mod 2^r.

The same holds for f inverse. No usual-order continuity, bounded displacement, or preserved residue structure is assumed. This is not yet full rigidity and is not stated for non-surjective self-embeddings.

## Proof

Write B_alpha for the one-sided right-rim state of the single seed at dyadic time alpha. Finite-width right registers are triangular permutations of dyadic order. Their seed return periods are unbounded: a common positive return period would return the full state to the seed, but physical forward support has greatest occupied index 2t. Thus alpha -> B_alpha is a continuous injection from compact Z_2 into the binary product space, and a homeomorphism onto the orbit closure.

For each alpha choose j_n -> infinity with j_n-1 -> alpha dyadically. A subsequence of f(j_n)-1 tends to a beta. For every fixed i, eventually j_n>i and f(j_n)>f(i), so preservation of the arc gives

    B_alpha(i) = B_beta(f(i)).

As f is onto, beta is unique by phase injectivity. Call it g(alpha). In the product space g is the restriction of the coordinate permutation f, because the preceding equality says precisely how it acts on every coordinate. Applying the construction to f inverse proves g is a homeomorphism and that the assignment respects composition. In particular, along every sequence going to infinity in the chronological labels and to alpha in the dyadic clock, the image phases tend to g(alpha).

For an explicit finite modulus, choose an output width w whose return period is divisible by 2^r. Let Q be the return period of the source prefix containing all indices f^(-1)(v) for v<w. For sufficiently late i and f(i), the output phase prefix of width w is read by the arcs from those finitely many known older labels. It depends only on i-1 modulo Q. This proves the uniform residue implication, with 2^ell=Q.

The boundary action is faithful: if g is the identity then each column trace equals that of its image under f. Only columns 1 and 2 can be interchanged by trace equality, and their arc forbids the interchange. The source alone is fixed, hence g fixes the seed phase 0; the all-ones phase -1 is fixed by every coordinate permutation. More generally g preserves exact support size and sends finitely supported phases to finitely supported phases. These give constraints for trying to remove the [bounded-displacement hypothesis](euclid_rule30_bare_tower_bounded_displacement_20261211.md).

## A finite certificate for the exceptional-support problem

Let a_w be the least highest occupied index of any state in the first width-w orbit whose time is at least ceil(w/2). Then a_w is nondecreasing: if a wider “late” state has top below w and projects to a physical early time of width w, it equals that whole physical state, so cannot be late in its own first orbit. Consequently a_w -> infinity is equivalent to saying that every finitely supported phase is an ordinary nonnegative integer. For the other direction, if a_w stays bounded, some fixed finite state realizes the minimum for infinitely many widths; it lies in the orbit closure and cannot be an early state.

Exact scans through widths 24,32,40,48,56,60,62,64 give a_w = 17,19,23,30,33,36,36,36. Hence any dyadic phase supported entirely in addresses 0–35 is an ordinary nonnegative integer time. This is a finite certificate, not the claimed asymptotic.

An exact width-80 replay raises the certificate: a_80=43, first attained at time 16126825363 during the 17179869184-step return, with word 000000000000000000000f3b66f588ef. Thus any phase supported in addresses 0–42 is an ordinary nonnegative integer. Independently, this certificate has nothing to do with the mod-2^36 label recovery: it asks how long *false early appearances* persist in larger width.

Compile with `g++ -O3` and pass the prefix width, e.g. 80.

```cpp
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using U=__uint128_t;
int main(int ac,char**av){if(ac!=2)return 2;const int w=atoi(av[1]);if(w<2||w>=127)return 3;U x=1,mask=(U(1)<<w)-1,bound=U(1)<<w,word=0;unsigned long long t=0,at=0;int best=w;
do{if(t>=unsigned((w+1)/2)&&x<bound){auto h=(uint64_t)(x>>64),l=(uint64_t)x;best=h?127-__builtin_clzll(h):63-__builtin_clzll(l);bound=U(1)<<best;word=x;at=t;printf("record %d t%llu\n",best,t);fflush(stdout);}x=(x^((x<<1)|(x<<2)))&mask;t++;}while(x!=1);
printf("width %d period %llu min %d t %llu word %016llx%016llx\n",w,t,best,at,(unsigned long long)(word>>64),(unsigned long long)word);
}
```
