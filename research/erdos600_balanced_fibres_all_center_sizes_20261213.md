# Balanced triangle fibres: exact packing at arbitrary center size

Builds on the [reciprocal charge atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a0fcffc0a30795be5db68edb9da2a663ab4b8a02/abstract-concepts/reciprocal-type-charges-for-triangle-fibres.md). A legal chart has shores A,B,C of sizes a,b,b. Every edge must have one or two triangular pages. For a≥3, put s=floor((a+1)/2), t=ceil((a+1)/2). Then the sharp leading bound is

    M(a,b,b) ≤ 8st b/(a+1).

For odd a equality holds exactly when b=m binom(a,s), m≥2. For even a≥4 equality holds exactly when b=m[binom(a,s)+binom(a,t)], m≥2. (Here b is positive.) In particular the odd-a coefficient is 2(a+1); the even-a coefficient is 2(a+1)−2/(a+1). At a=4 this is 48/5, versus 11 from the earlier general charge. Padding with isolated vertices proves M(a,b,b)=8st b/(a+1)+O_a(1).

## Reciprocal capacity certificate

At a BC edge let u and v see p and q centers, and let x∈{1,2} be their common-center count. Then p+q≤a+x. Put K=4st/(a+1). Charge the edge x(K−p)/(2p) at u and x(K−q)/(2q) at v. Their sum is at least one if K≥2(1+1/x)pq/(p+q). For x=1 maximize with p+q=a+1 and the most equal integer split, giving K. For x=2 the required value is at most 3(a+2)/4 < K for every a≥3. At a vertex with p>0 the sum of x is at most 2p. Since K>a, its total charge plus its p spokes is at most K. Vertices with p=0 contribute zero. This proves the bound; the argument also proves the upper K(b+c) on unbalanced shores. Equality in the balanced bound forces x=1 on every BC edge, all spokes to have exactly two pages, and {p,q}={s,t} on each cross edge.

## Physical equality chart and classification

For a B-type S of size s, a neighbor of size t using marked center i∈S must have exactly T=([a] minus S) union {i}. Its intersection with S is {i}; so every incidence at center i requires precisely a 2-regular bipartite cross graph between these two types. Conversely each such 2-regular link can be realized, when both types have m copies and m≥2, by the two offsets 0,1 on a cyclic list of copies. Spokes get two pages; cross edges get one.

The bipartite graph of s-types and t-types with these links is connected: a swap S→(S minus {j}) union {k} joins through the common type ([a] minus S) union {j}. Every t-type has a neighbor, so the swaps connect all types. Equality therefore forces equal positive multiplicity on the whole component for every occupied orientation. For odd a there is just one component and this yields the stated divisibility. For even a there are two opposite orientation components. Each has constant multiplicity, say m1 and m2; equality of shore sizes forces m1=m2 because binom(a,s)≠binom(a,t). This is also sufficient and classifies the allowable cross graphs at equality. The argument is about the one-chart fibre optimum, not the global shared allocation for Erdős #600.
