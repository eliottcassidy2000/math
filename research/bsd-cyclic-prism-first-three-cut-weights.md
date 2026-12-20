# The first three weights of the cyclic prism insertion code

This is the **local** difference code after the trusted old switching class is gauged away, not the full recursively concatenated bank. It refines [Hadamard's local prism spectrum](https://github.com/eliottcassidy2000/math/blob/e3114cba6b6601c896263f0fbe9d2b65db65410e/research/hadamard-bsd-prism-local-weight-spectrum.md) and the [second-weight classification](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md) for the explicit cyclic matchings of the [nested bank](https://github.com/eliottcassidy2000/math/blob/026f1c8ccb15f354a7c64c2e6a1fa784789c3f16/research/bsd-mixed-triangle-nested-optimal-banks-all-distances.md).

Put r=d−1 and take n≥d≥4. The base G has two n-vertex shores, with a root i joined to leaves i+s for 0≤s<r (indices mod n). The comparison graph is G times K₂. Cut discrepancies are counted modulo complement; since the graph is connected, this counts the actual distinct nonzero codewords. The first three weights and multiplicities are:
```
d           4n
2d−2        2nd
2d          2n(4n−d−1)+1[n=d]                      if d≥5
8           (17n²+35n)/2 + 6·1[n=4]                if d=4
```
There are **no** weights strictly between d and 2d−2 or at 2d−1. The isolated all-rung word at n=d is responsible for the small additive exception; it cannot be accounted for by independently counting the two marginal cuts.

## Base cut lemma

For subsets X of the roots and Y of the leaves the base cut size is
```
sum_{s=0}^{r−1} |(X+s) △ Y|.
```
If the two cardinalities differ, the cut costs at least r times their difference. Equality at r requires that the sizes differ by one and all the smaller sets are contained in the larger. By exchanging shores and negating the indices we may suppose |Y|=|X|+1. The union of X,X+1,X+2 has size at least min(n,|X|+2) for nonempty X: adding the next translate strictly enlarges any proper nonempty union until it fills the circle. Hence either X is empty and Y is a singleton, or Y is full and X lacks a singleton.

If the two cardinalities agree and the cut is nontrivial, each nonzero summand is at least two. With at most one zero summand this costs at least 2r−2. With two or more zeros, X has a proper period t (2≤t<n divides n), zeros occur in one class modulo t, and each nonzero summand is at least 2n/t≥4 by repetition. The cost is then at least 4 floor(r/2)≥2r−2. So at r≥3 the only minimum cuts are singletons and complements. At r≥4 there is also **no cut of size r+1**: equal sizes cost at least 2r−2>r+1, sizes differing by at least two cost 2r, and if they differ by one the sum has parity r.

## Counting the prism

Let S,T be the two layer sets on the 2n vertices of G. Their weight is the sum of their base cut sizes plus |S△T|.

- **Both layers trivial:** besides the zero word, there is exactly one word of weight 2n, all rungs. It enters the displayed range only when n=d.
- **Exactly one partial layer:** normalize the other to empty. For a subset of size s this costs ds−2e(S). A singleton has weight d. An adjacent pair has weight 2d−2 and a nonadjacent pair has weight 2d. For d≥5 and 3≤s≤d+1, the bipartite edge bound gives ds−s²/2>2d (check both endpoints of the concave function). For s≥d+2 the base mincut plus the rungs is already >2d. At d=4 there are two extra contributions at weight eight: three vertices inducing a two-edge path, or four inducing a square. A five-set cannot attain the minimum base cut, and larger sets cost too much. The base cubic graph has 6n induced three-vertex paths and n squares, except n=4 has six squares instead of four: two cyclic neighborhoods of size three overlap in two elements precisely for consecutive roots when n≥5, while at n=4 every pair overlaps in two.
- **Both layers partial:** the horizontal sum is at least 2d−2. At weight 2d−2, the sets must be the same minimum cut, giving 2n. At 2d−1 they would either be equal (even weight), or be mincuts differing in one membership bit (impossible for two singletons or their complements). At 2d and vertical weight two, distinct singleton cuts give 2n(2n−1) choices. At vertical weight one, one layer must be a mincut and the other cost r+1: possible only at d=4, when one is a singleton and the other an adjacent pair containing it, contributing 4|E(G)|=12n. At vertical weight zero the common layer requires a base cut of size d, also only possible at d=4.

For the last cubic count, a base size-four cut must have equal cardinalities: a difference of one gives odd weight, and a difference of two costs at least six. At least one of the three summands is zero, so Y=X+s. At s=1 the two remaining terms are both two exactly for nonempty proper circular arcs (n(n−1)/2 modulo complement). With s=0 or 2, a difference of two under shift one forces an arc, and under shift two it then forces a singleton or its complement (n choices for each endpoint shift). The only alternative is a second zero: period two, nonzero shift cost n, possible only at n=4. The one extra complementary class is the parity class. This gives n(n−1)/2+2n+1[n=4] base size-four cuts and the stated cubic coefficient.

## Replay

The loop uses Gray-code updates and checks all discrepancy classes in six instances, up to 24 prism vertices.
```js
function check(n,d){
 const N=4*n,L=2*n,r=d-1,B=Array(N).fill(0),link=(a,b)=>{B[a]|=1<<b;B[b]|=1<<a;};
 for(let a=0;a<2;a++)for(let i=0;i<n;i++)for(let s=0;s<r;s++)link(a*L+i,a*L+n+(i+s)%n);
 for(let v=0;v<L;v++)link(v,v+L);
 function pop(u){let s=0;for(;u;u&=u-1)s++;return s;}
 let G=0,v=0,w=0;const H=Array(2*d+1).fill(0);H[0]=1;
 for(let a=1;a<1<<(N-1);a++){
   const v=31-Math.clz32(a&(-a)),b=1<<v;
   const c=pop(G&B[v]);w+=(G&b)?2*c-d:d-2*c;
   G^=b;if(w<=2*d)H[w]++;
 }
 return H;
}
for(const [n,d] of [[4,4],[5,4],[5,5],[6,4],[6,5],[6,6]]){const h=check(n,d),q=d===4?(17*n*n+35*n)/2+6*(n===4):2*n*(4*n-d-1)+(n===d);
 if(h[d]!==4*n||h[2*d-2]!==2*n*d||h[2*d-1]!==0||h[2*d]!==q||h.slice(d+1,2*d-2).some(x=>x))throw Error([n,d,h,q]);
 console.log(n,d,h);
}
```
