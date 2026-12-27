# An exact marked-tournament realization of the k-nacci exceptional-point ladder

2026-12-27. Two distinct physical realizations, with explicit interfaces. This is not an assertion that the ordinary Hamilton count of an unmarked tournament satisfies the k-nacci recurrence.

## Statement

For n>=0, k>=2 write R(n,k;x) for the composition polynomial of n with tile sizes 1,...,k, singleton weight 1, every other tile weight x. R(0)=1, R(n)=0 for n<0. Then
```
R(n)=R(n-1)+x sum_{j=2}^k R(n-j)
sum_{n>=0} R(n)t^n = 1/[1-t-x(t^2+...+t^k)].
```
There exist strongly connected tournaments on 3n vertices (n>=1) with a three-valued **arc marking** such that their weighted Hamilton path polynomial at the forbidden-mark value y=0 is exactly R(n,k;x). Independently, tournaments on 2n-1 vertices have a marked odd-cycle packing polynomial with the same specialization. Both are bijective, not just characteristic-root matches.

## 1. Hamilton path compiler: three vertices per site

At each site i in [1,n], use a_i,b_i,c_i. The permitted arcs and their weights are:
- a_i -> a_(i+1), b_i -> c_i, c_i -> b_(i+1), c_i -> a_(i+1), where indices exist: weight 1;
- a_j -> b_i for 0<=j-i<k: weight 1 for j=i, weight x otherwise.

There are no opposite arcs in this list. Complete arbitrarily to a tournament, assigning weight y to every other arc, reserving c_n -> a_1 as one such arc. The latter closes the ordinary monomer path to a directed Hamilton cycle, so the full tournament is strong. Define H(x,y) by summing products of arc weights over **all** its Hamilton paths. Setting y=0 selects exactly the permitted paths; there is no appeal to cancellation.

A tile [i,j] of length j-i+1 has the unique word
```
a_i a_(i+1) ... a_j b_i c_i b_(i+1) c_(i+1) ... b_j c_j.
```
Concatenate tiles via c_j -> a_(j+1). Exactly one x-arc occurs in each nonsingleton tile.

Conversely any permitted Hamilton path starts a_1 (no permitted incoming edge) and ends c_n (no permitted outgoing edge). Suppose a prefix has exhausted sites <i and is now at a_i, as is true initially. The initial a-run reaches a_j and takes a permitted arc to b_t, i<=t<=j. If t>i then c_(t-1) cannot already have been visited: b_(t-1), its unique permitted predecessor, was not visited in the a-run. Yet both successors of c_(t-1), namely b_t and a_t, have now been visited. It cannot be the terminal c_n, since t-1<n. Contradiction. Hence t=i and j-i<k. Each b_u must immediately go to c_u; for i<=u<j, the successor a_(u+1) was already visited, forcing c_u -> b_(u+1). At c_j, the path must exit to a_(j+1) if j<n: otherwise both predecessors of a_(j+1), a_j and c_j, would be spent. For j=n it terminates. Induction parses the entire path uniquely into the stated tiles. Therefore H(x,0)=R(n,k;x).

Notice the necessity of the third vertex in this particular compiler: replacing b_i -> c_i -> a_(i+1) by b_i -> a_(i+1) would make an antiparallel pair with the return arc a_(i+1) -> b_i. A tournament is not an arbitrary digraph.

## 2. Odd-cycle packing compiler: two vertices per site minus one

Take the single increasing spine
```
v_1 -> w_1 -> v_2 -> w_2 -> ... -> w_(n-1) -> v_n
```
and permit all return arcs v_j -> v_i with 1<=j-i<k. Complete to a tournament, marking all other arcs forbidden. For n>=2 one may orient the closing edge v_n -> v_1 (if not already permitted) to ensure strength. Retain weights 1 on spine edges, and x on each **cycle** in the odd-cycle packing polynomial (not x on every arc). Give each cycle an additional weight y to the power of the number of its forbidden arcs. The y=0 specialization selects precisely vertex-disjoint odd cycles of the permitted subgraph.

Every directed simple cycle in that subgraph is exactly one interval:
```
v_i w_i v_(i+1) ... w_(j-1) v_j -> v_i
```
of odd length 2(j-i)+1. Indeed, begin at the least spine index visited. Before the first backward edge the path follows successive spine sites, so the first return necessarily revisits a vertex; simplicity forces it to be the closing edge. The intervals have 2<=j-i+1<=k. Two such cycles are disjoint iff their intervals of site indices are disjoint (an auxiliary w_s is shared only when the corresponding v sites also overlap). Unused v sites are the monomers. This gives a weight-preserving bijection between cycle packings and tilings of [1,n]. Thus the marked odd-cycle polynomial is again R(n,k;x), with no arbitrary reduction to a formal companion.

In the two compilers the size parameter is the number of named sites, not tournament order. At n=0 use the empty object by convention. At n=1 the odd-cycle compiler is just one vertex.

## 3. True exceptional points and the retained interface

The denominator is D(t)=1-t-x sum_{j=2}^k t^j, whose reciprocal characteristic polynomial is P(z)=z^k-z^(k-1)-x sum_{j=0}^{k-2}z^j. At x!=0, D has degree k and its numerator 1 cannot cancel any root. Consequently at every critical coupling from the exact [all-order root chart](https://github.com/eliottcassidy2000/each-problem/commit/ff949d98d1737e295bd5450d9ef78d8994731d46), a nonzero double root d produces an actual nonzero (n+1)d^n coefficient in the physical count: the generating function has a genuine double pole at t=1/d. It is not merely a repeated eigenvalue in an unreachable state. These includes the two cubic gold couplings and their higher-order ladders. At negative x this is a signed partition function; at positive x it is an ordinary nonnegative weighted count but the defective eigenvalue need not control leading growth. At x=0 R(n)=1 and the degree drops.

The interface consists of the named spine or three-site block coordinates and the permitted-arc mask. Forgetting the mask changes the count; no unmarked tournament claim is implied. In particular ordinary odd-cycle packing fugacity 2 is fixed by the directed triangle, and this construction does not derive x=2 from the k-nacci growth constant. The two distinct physical compilers have the same marked recurrence but different order and invariants.

## 4. Independent finite replay

Exhaustively enumerated permitted Hamilton paths and all vertex-disjoint simple odd-cycle sets separately for 1<=n<=9, 2<=k<=8 (63 parameter pairs), then compared their x-coefficient vectors with the recurrence. All matched; n=9,k=8 gives [1,35,126,84,9]. The following Python replay does not depend on the bijection in either enumeration:
```python
def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]
def renewal(n,k):
    r=[[1]]
    for i in range(1,n+1):
        p=r[-1]
        for j in range(2,min(i,k)+1): p=add(p,[0]+r[i-j])
        r.append(p)
    return r[n]
def paths(n,k):
    N=3*n; A=[[] for _ in range(N)]
    for i in range(n):
        A[3*i+1].append((3*i+2,0))
        for t in range(max(0,i-k+1),i+1):
            A[3*i].append((3*t+1,int(t<i)))
        if i+1<n:
            A[3*i].append((3*i+3,0))
            A[3*i+2].extend([(3*i+4,0),(3*i+3,0)])
    out=[0]*(n//2+1)
    def visit(v,b,d):
        if b==(1<<N)-1:
            out[d]+=1; return
        for u,w in A[v]:
            if not (b>>u)&1: visit(u,b|(1<<u),d+w)
    visit(0,1,0)
    while len(out)>1 and not out[-1]: out.pop()
    return out
def packings(n,k):
    N=2*n-1; A=[[] for _ in range(N)]
    for i in range(N-1): A[i].append(i+1)
    for j in range(1,n):
        for i in range(max(0,j-k+1),j): A[2*j].append(2*i)
    cycles=[]
    for s in range(N):
        def visit(v,b,d):
            for u in A[v]:
                if u==s and d%2: cycles.append(b)
                elif u>s and not (b>>u)&1: visit(u,b|(1<<u),d+1)
        visit(s,1<<s,1)
    out=[0]*(n//2+1)
    def sets(i,b,d):
        out[d]+=1
        for j in range(i,len(cycles)):
            if not b&cycles[j]: sets(j+1,b|cycles[j],d+1)
    sets(0,0,0)
    while len(out)>1 and not out[-1]: out.pop()
    return out
for n in range(1,10):
    for k in range(2,9):
        assert paths(n,k)==packings(n,k)==renewal(n,k)
```

## Archive bridges and next test

- [March S117 k-nacci identity](https://github.com/eliottcassidy2000/math/commit/fffdeb2fccdf8f59a3757105114b53fd3d1a8c1b): the identity rho+rho^(-k)=2 is exact, but now the renewal law has a precise marked physical definition rather than being inferred from the shared evaluation point.
- [THM-224](https://github.com/eliottcassidy2000/math/blob/1ac13621d47aac3b5b0d5ee322f65bf096fbc26e/01-canon/theorems/THM-224-golden-exceptional-points.md): the all-order exceptional roots lift to actual nonzero double-pole contributions.
- [Dimension axis](https://github.com/eliottcassidy2000/math/blob/1ac13621d47aac3b5b0d5ee322f65bf096fbc26e/07-reflections/the-dimension-axis.md): it is tile length, not minimum directed cycle size, that changes the recurrence. The explicit odd-length compiler preserves overlaps.
- [Abstract structures](https://github.com/eliottcassidy2000/abstract-structures): the two path/packing encodings share a marked tiling interface; the lost datum is the zero-mask on completion. Natural next test: can an unmasked strong-tournament family realize R(n,k;2), or an equally explicit transfer with only a single global fugacity and no zero arc mask? This paper does not answer it.
