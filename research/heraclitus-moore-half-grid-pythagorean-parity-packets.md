# Half-grid midpoints and the first nontrivial Moore edge packet

The old [halves/evens/odds atlas](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/absolute_dyadic_completion_moore_half_rails_20261209.md) distinguishes the parity sheets of (a,b) → ((a+b)/2,(a−b)/2), and the [abstract triple atlas](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/session163_ternary_triples_20261103/triple_codec/NOTE.md) separates a named parity address from an actual Pythagorean side length. Apply that distinction to the [Moore adjacency code](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/moore57_branch_rank_and_binary_code_20261201/README.md) and the [weighted tie displacement](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md). This is about a packet of legal graph edges, not a bound on arbitrary tie certificates.

On grid numerators, two lists with difference z have an integral midpoint exactly when z is even coordinatewise. Dividing an odd coordinate moves it to the strict-half sheet. Here associate to an oriented graph edge uv the integer vector F(e_v−e_u), with F=A+8I in degree 57, or A minus the even nonprincipal eigenvalue times I in the known odd-degree examples. Signs disappear modulo two. For t distinct graph edges their summed displacement is even iff A1_S=0 mod 2, where S is the odd-degree vertex set of the chosen edge packet. Cyclic packets can have S empty. We ask for the first **nonempty** such S, so that the two parity legs did not already cancel before projection.

## The edge budget and its first shell

For an odd-degree Moore graph of degree d≥3, let s=|S|, e=e(G[S]), and b_x=|N(x)∩S|. If A1_S=0 all the b_x are even. Counting incidences and common neighbors gives
```
sum_x b_x = ds
sum_x binom(b_x,2) = binom(s,2)−e
s(s−d−1) = 2e + sum_x b_x(b_x−2).
```
These are exact named counts. Nonempty S has even size and s≥d+1; if s=d+1 it is independent. Independently, the t selected edges must give an odd incidence at each member of S, so s≤2t and at least s−t chosen edges are internal to S. (Count one incidence per selected edge plus one more only for an internal edge.)

If t≤(d+1)/2, these conditions force s=d+1 and the chosen edges to be a perfect matching inside an independent set, a contradiction. If t=(d+3)/2, s=d+1 is still impossible since then s−t>0. Thus s=d+3=2t, so the chosen graph edges form a perfect matching on S. All induced degrees in S are positive and even, so e≥s. The displayed identity becomes 2s=2e+sum b_x(b_x−2); all terms of that last sum are nonnegative. Therefore e=s, every b_x is 0 or 2, and S induces a disjoint union of even cycles (it is 2-regular and has a perfect matching). Conversely every such S with exterior b_x in {0,2} makes either alternating choice of matching on each cycle work. In degree 57 the lower bound is **30 edges** and the equality carrier has **60 vertices**. This improves the raw word-size read for edge packets; it does not assert an equality carrier exists.

## Three layers and an abstract Pythagorean read

At equality put T={x outside S : b_x=2} and U={x outside S : b_x=0}. Their sizes at d=57 are 1650 and 1540. Since A1_S=2(1_S+1_T) over the integers, applying A again and using A²+A=(d−1)I+J gives the exact equitable quotient
```
             S   T   U
S            2  55   0
T            2  27  28
U            0  30  27
```
For example, at U, the thirty T neighbors pair up all sixty names of S via their two-step paths; there are no other two-step routes to S.

Orient the chosen matching from alternating minus to plus on each cycle, and write w for its signed boundary (+1 and −1 on S). The two spectral legs w₊,w₋ are the orthogonal projections onto eigenvalues 7 and −8, computed over Q with odd denominator 15. They are not side lengths of a lattice triangle. The literal Pythagorean statement is ||w||²=||w₊||²+||w₋||². Here <w,Aw>=−2·60, since both cycle neighbors have the opposite sign; thus the two energies are exactly **24 and 36**, respectively. In the repeated half-address chart, Fw/2=15w₊/2 is integral. It equals 3w on S, zero on U, and gets a value in {−1,0,1} on T from the two contacted signs. Its squared norm is 1350, with 540 on S. Consequently exactly **405** T labels see two plus signs, **405** see two minus signs, and **840** are mixed. The equality of the first two counts uses the zero sum of Fw/2. This records the overlap, not just separate even and odd counts.

## Petersen control

At degree three the threshold is three edges. Use the two-subsets-of-five model with disjointness adjacency. Exact replay finds 20 successful triples of edges over 10 different six-vertex carriers, each an even hexagon with two choices of matching. This is a finite positive control, not a lift from degree three to degree 57.

```js
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(!(V[i]&V[j]))E.push([i,j]);
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const nb=V.map(v=>V.reduce((s,w,j)=>s|((v&w)?0:1<<j),0));
const good=x=>x&&nb.every(n=>wt(n&x)%2===0);
const ans=[0,0,0,0], supports=new Set();
for(let S=1;S<1<<E.length;S++){const k=wt(S);if(k>3)continue;let x=0;E.forEach(([u,v],j)=>{if(S>>j&1)x^=(1<<u)|(1<<v);});if(good(x)){ans[k]++;supports.add(x);}}
if(ans.join()!=="0,0,0,20"||supports.size!==10)throw Error("Petersen packet census");

```
