# Erdős #151 for every K₄-free 8-regular circulant

2026-12-12 · ramanujan

**Theorem.** Every (K_4)-free undirected 8-regular circulant has
a red/blue edge coloring with no monochromatic triangle. In
particular Erdős #151 holds for this entire subclass, at every
cyclic order. The proof below needs just two small explicit
colorings, on orders 12 and 15. It does not prove #151 for general
(K_4)-free graphs.

Write [a] for the opposite step pair ±a in the cyclic vertex
group G. There are exactly four such pairs: a cyclic group has
at most one involution and the valency is even. Use the
[distance criterion](riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md)
and [order-nine coset repair](ramanujan_erdos151_circulant_order_nine_gluing_20261212.md)
if there is no order-three step. Henceforth write q for an
order-three step and Q for its subgroup. The other three types
will be called ordinary.

## 1. No order-six step

Give each ordinary type a constant color initially. Each
two-type triangle on ordinary edges requires the opposition
constraint [a]—[2a], with both types ordinary. This graph on
three types cannot have a triangle: an odd cycle would be a
directed doubling 3-cycle, by the outdegree-one rule. The
starting step would have order dividing 7 or 9 from 8a=±a.
In order 7 the three types form a (K_7); in order 9 they,
together with q, form a (K_9). Both are forbidden. A triangle
of three distinct ordinary types is safe as soon as the
colors on the three types are nonconstant.

No ordinary step projects to zero or an involution in G/Q:
otherwise its order divides six. A triangle involving q and
an ordinary edge therefore uses two *distinct* ordinary types
whose images agree up to sign in G/Q. At most one pair of
types can coincide this way. If all three coincided, between
two appropriate Q-fibers they would give three distinct
perfect matchings and hence all nine cross edges; both fibers
are triangles, yielding (K_6).

For that single merged pair choose orientations s,t with
(t=s+q) after choosing the sign of q. Impose one additional
opposition edge [s]—[t]. If the opposition graph is still
bipartite, choose its two colors, nonconstant on the three
types (automatic if there is at least one opposition edge,
free otherwise). Independently color each q triangle using
both colors. Every mixed triangle now meets two opposite
ordinary colors, so it is already safe.

If the extra opposition produces an odd cycle, the third type
[u] is adjacent to both [s] and [t] via doubling. There are
only these possibilities:

- Both double to [u]. Then 2s=−2t since 2s=2t would give
  2q=0. Hence 4s=−2q=q; the order of s is exactly 12 (not
  3 or 6), and the four types are [1],[2],[4],[5] in units
  of s in that subgroup.
- They form a directed chain, say [s]→[u]→[t]. The reversed
  role of s,t is equivalent after reversing q. Then
  (t=4s) or (t=-4s). The first gives (q=3s), so s
  has order 9 and the four types give (K_9), impossible.
  The second gives (q=-5s), so s has order 15 (not 3),
  and again the types are [1],[2],[4],[5] in its subgroup.
- [u] cannot double to two distinct types.

The two small palettes below handle the surviving cases, and
the coloring is copied to every coset.

## 2. An order-six step a is present

It is unique up to sign, and [2a]=[q]. Color each a-cycle
alternately; color each q-triangle with both colors. If
neither other type doubles to [a], color the remaining two
types oppositely with constants. This suffices: a triangle
with repeated a can only close on q (and alternating a
edges prevent a monochromatic triangle). A triangle with
two distinct types other than a,q already has opposite
colors. A triangle with precisely one a and two equal other
types would require one of them to double to [a], contrary
to the case assumption. A triangle with a, q and exactly
one other type cannot occur: the a and q steps project to
an involution and zero respectively in G/Q, and a second
type projecting to that involution would also have order
dividing six, impossible. Finally a two-type triangle
with q and a repeated ordinary type other than a would
force a second order-six type (or a second order-three
type), also impossible.

Otherwise choose a type [b] with [2b]=[a]. It has order 12,
and [a],[q] become [2],[4] in units of b in the subgroup
H it generates. There is one type [c] left. If c is in H
it must be [3] or [5]; [3] gives the clique on 0,1,2,3.
Use the order-12 palette below in case [5]. If c lies
outside H, first color the graph using [1],[2],[4] within
each coset, using that same local palette with [5] omitted.
A triangle cannot use one c-edge and two H-edges, or three
c-edges (c is not of order three). If it can use two c-edges,
then 2c lies in H and c has order two modulo H. In particular
its cycles have even length, and alternating their colors
repairs every such triangle. If there is no such triangle
its color is unrestricted.

## Explicit small palettes

On either Z/12 or Z/15 declare positive steps 1,2,4,5.
Color {x,x+s} by reading the x mod 3 entry of the word for s:
`001, 100, 001, 100`, respectively. This colors every
edge of the stated type unambiguously. Direct finite replay:

```js
const r=(x,n)=>(x%n+n)%n;
for (const n of [12,15]) {
  const P=new Map([[1,'001'],[2,'100'],[4,'001'],[5,'100']]);
  function edge(x,y) {
    const d=r(y-x,n);
    return P.has(d) ? P.get(d)[x%3] : P.get(n-d)?.[y%3];
  }
  let T=0;
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)
    for(let z=y+1;z<n;z++) {
      const a=edge(x,y),b=edge(x,z),c=edge(y,z);
      if([a,b,c].includes(undefined))continue;
      T++;
      if(a===b&&b===c)throw Error([n,x,y,z]);
    }
  console.log({n,T});
}
```

## Scope

The order-three mark is sufficient outside two tiny subgroup
charts and the isolated order-six/12 chain repair above; a
global period-three coloring is not claimed. The numerical
implication for #151 is the standard coloring argument:
turn edges lying in no triangle red, then the red graph
is still triangle-free and a red-independent set cannot
contain a maximal clique with at least two vertices. In the
present regular graphs there are no isolated vertices.
