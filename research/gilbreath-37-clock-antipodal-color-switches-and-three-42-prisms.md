# Three decorated 42-vertex prisms in the period-37 switch graph

In the [point-pencil coloring](https://github.com/eliottcassidy2000/math/blob/a2759db953ccdc278c6b595c82242653e20c1f99/research/gilbreath-period37-trisecant-point-pencil.md), the trace color pairs i and −i. Quotient its 36 directions to 18 pairs, retaining whether an edge changes sheets. Each pair of distinct quotient vertices has two edges of opposite signs and different colors. All nontrace colors remain matchings.

**Two-color law.** Of the unions of two nontrace colors, exactly 153 contain a cycle, always one negative digon. No longer cycles occur. A negative digon lifts to an alternating four-cycle upstairs. A pair of colors therefore identifies at most one such switch site.

**Color graph.** Put the 171 colors at vertices and join the two colors at each of the 153 quotient pairs (trace is isolated). The graph is **three 42-vertex components, six triangles, and 27 isolated vertices**. The 42-components are isomorphic and Frobenius cycles them. Each is a triangular prism with three vertical edges unchanged and both rims cyclically oriented compatibly with the vertical matching. Replace each rim edge by a four-edge path, attaching a leaf at the first interior vertex and a path of length two at the third. This gives 6 original vertices, 18 rim subdivision vertices, and 18 off-rim vertices.

## The actual sheet switch

Put t_i=ζ^i+ζ^(−i) and u_i=ζ^i/t_i. Then u_(-i)=u_i+1 and
```
t_(i−j)/(t_i t_j) = u_i+u_j.
```
The two uncompressed pencil labels at a quotient pair are thus x and x+1. The projective labels are their power-511 images in C/J*. The formula identifies the native XOR before quotienting, rather than treating all two-color pairs as independent switches.

## Exact replay

Append to the field setup in the [37-direction certificate](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset-quotient.md). The color coordinate is exponent in the generator g^1533. A positive sign bit records the edge to −j instead of j.

```python
from collections import Counter,defaultdict
from itertools import combinations
t=[Pw(z,i)[1] for i in range(37)]
g=Pw((2,0),1533)[0]
ix={Pw((g,0),i)[0]:i for i in range(171)}
colors=defaultdict(list)
C={i:set() for i in range(171)}
for i,j in combinations(range(1,19),2):
    inv=Pw((m(t[i],t[j]),0),q-2)[0]
    a,b=(ix[Pw((m(t[k],inv),0),511)[0]] for k in (j-i,i+j))
    assert 0 not in (a,b) and a!=b and b not in C[a]
    C[a].add(b); C[b].add(a)
    colors[a].append((i,j,0)); colors[b].append((i,j,1))
for A in colors.values():
    assert len({u for i,j,s in A for u in (i,j)}) == 2*len(A)

def comp(G):
    unseen=set(G)
    while unseen:
        S={min(unseen)}; todo=list(S)
        for u in todo:
            for v in G[u]:
                if v not in S: S.add(v); todo.append(v)
        yield S
        unseen-=S

cycles=Counter()
for a,b in combinations(colors,2):
    adj=defaultdict(list); signs={}
    for k,(i,j,s) in enumerate(colors[a]+colors[b]):
        adj[i].append((j,k)); adj[j].append((i,k)); signs[k]=s
    for S in comp({i:[j for j,k in row] for i,row in adj.items()}):
        es={k for i in S for j,k in adj[i]}
        if len(es)==len(S): cycles[len(es),sum(signs[k] for k in es)%2]+=1
assert cycles=={(2,1):153}

cc=list(comp(C))
assert Counter((len(S),sum(len(C[i]) for i in S)//2) for S in cc) == {
    (42,45):3, (3,3):6, (1,0):27}
large=[S for S in cc if len(S)==42]
assert [{2*i%171 for i in S} for S in large] == large[1:]+large[:1]

S=large[0]; core=set(S)
while True:
    cut={u for u in core if len(C[u]&core)<2}
    if not cut: break
    core-=cut
assert len(core)==24
B={u for u in core if len(C[u]&core)==3}
rim=[25,61,142]; rim2=[146,110,29]
assert B==set(rim+rim2)
off=set()
for a,b in zip(rim,rim2): assert b in C[a]
for T in (rim,rim2):
    for a,b in zip(T,T[1:]+T[:1]):
        hits=0
        for u in C[a]&core:
            prev=a; buf=[]; foot=[]
            while u not in B:
                ext=C[u]-core
                if ext:
                    assert len(ext)==1
                    v=next(iter(ext)); branch=[v]
                    if len(C[v])==2:
                        w=next(iter(C[v]-{u})); assert len(C[w])==1
                        branch.append(w)
                    else: assert len(C[v])==1
                    foot+=branch; buf.append(len(branch))
                else: buf.append(0)
                prev,u=u,next(iter((C[u]&core)-{prev}))
            if u==b: assert buf==[1,0,2]; off.update(foot); hits+=1
        assert hits==1
assert off==S-core
```

The relevant archive transfers are [the cyclotomic signed clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc), [K4 signed comparison fibers](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), and the [three planar tilings versus five Platonic solids](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7). This is an exact graph for the folded auxiliary register. The decorated prism is not identified with a Moore graph, a Platonic solid, or an actual prime-gap carrier.
