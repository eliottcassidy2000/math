# A Petersen seed fixes all candidate leaves for a Hoffman–Singleton completion

This sharpens [Hadamard's four-branch selector](hadamard_moore57_four_branch_unique_hs_completion_and_packing_20261211.md).
All statements about degree 57 are necessary conditions in a
hypothetical Moore graph, not a nonexistence proof.

## The exterior budget

In a rooted matching lift take \(r\ge2\) selected branches with
\(t\) leaves in each, closed under all mutual matchings.
There can be at most \(t-r+1\) external branches whose images
of the selected leaves agree from **every** selected branch.
Indeed fix two selected fibers. Of their \(t^2\) ordered
pairs with one vertex in each, \(t\) are adjacent, and
the other \(r-2\) selected fibers give \(t\) distinct pairs
apiece with a selected common neighbor. These sets are
disjoint by absence of triangles and quadrilaterals.
Each qualifying external fiber likewise consumes \(t\)
different pairs with a unique common neighbor there.
The claimed cap follows. At four six-leaf branches,
the compatibility test therefore examines at most **three**
surviving external branches. Completion requires exactly
three and all three mutual matches; there is no arbitrary
larger graph on which to search for a triangle.

## Start with a Petersen seed, not a six-set

Suppose a rooted Petersen subgraph has two chosen leaves
in each of three branches \(C\). For every outside branch
\(j\), the images of the three pairs in its fiber are
pairwise disjoint, because a duplicate would be a common
neighbor of two Petersen vertices outside their geodesically
closed graph. Their union \(S_j\) is therefore an exact
six-set, and is the only possible set of leaves in \(j\)
for an extending Hoffman–Singleton graph.

Map \(S_j\) back into each of the three original fibers.
This gives a triple of six-set marks. Discard a mark
if these six-sets do not contain the original pairs
or fail any original inter-fiber match. An extending HS
must choose its four added branches from a single
triple-mark group. Every group has at most **four**
members by the exterior budget with \(r=3,t=6\).
Consequently completion is a per-group test: take all
four members of a group of size four and check their
six mutual matches. It produces exactly the HS
completions through the seed. Distinct completions use
disjoint outside branches, giving at most thirteen
extensions of any rooted Petersen seed.
This recovers a completion without ever guessing a six-set.

## \(K_{3,3}\) on the four-branch comparison labels

In the HS graph every restriction to three rooted fibers
on six leaves each splits as three six-cycles. They give
35 times three, or **105**, Petersen seeds through a root.
The exact replay below checks all fifty roots in the
usual two families of five pentagons/pentagrams model of
the unique HS graph.

Now mark any four of its rooted fibers and identify their
six labels by matching to one anchor fiber. The other
three inter-fiber permutations become three fixed-point-free
involutions \(p,q,r\) on those same six labels, by the
six-cycle fact. Their transposition edges are pairwise
disjoint: a shared edge would give a four-cycle through
the anchor. They are triangle-free as a combined graph,
because a triangle would use all three colors and lift to
a triangle in the three nonanchor fibers. The resulting
simple cubic graph on six labels is thus \(K_{3,3}\)
(by the equality case of Mantel's bound).
This supplies a concrete rejection test for a putative
four-fiber HS component: six leaves per fiber alone is
not the whole local pattern; its three anchor-normalized
matchings must partition the edges of a \(K_{3,3}\).

~~~js
const bits=Array.from({length:50},(_,i)=>i);
const m=x=>((x%5)+5)%5;
function has(x,y){
 const p=x>=25,q=y>=25,a=(x%25)/5|0,b=x%5,c=(y%25)/5|0,d=y%5;
 if(p===q)return a===c&&(p?[2,3]:[1,4]).includes(m(b-d));
 return p?m(b-d-a*c)===0:m(d-b-a*c)===0;
}
let count=0;
for(const o of bits){
 const C=bits.filter(i=>has(o,i));
 if(C.length!==7)throw Error("degree");
 const F=C.map(c=>bits.filter(i=>i!==o&&has(c,i)));
 const lt=(x,f)=>f.find(y=>has(x,y));
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
   const P=x=>lt(lt(lt(x,F[j]),F[k]),F[i]);
   for(const a of F[i])if(P(a)===a||P(P(a))!==a)throw Error("six-cycle");
   count++;
 }
}
if(count!==1750)throw Error("triple count");
~~~

## A fixed pentagon sees a genuine pair packing

Root a pentagon at \(o\). It specifies two branches and one
matched leaf in each. In the HS graph every choice of a third
branch determines exactly one Petersen seed on this pentagon,
by taking the six-cycle through the specified leaf in the
three-fiber restriction. Thus each HS pentagon lies in
exactly five of its Petersen subgraphs. Equivalently, the
105 rooted seeds give \(50\cdot105/10=525\) unrooted Petersen
subgraphs in an HS graph.

Now fix a pentagon in the hypothetical ambient Moore-57 graph.
Its HS extensions give five-subsets of the 55 outside branches.
Different extensions' subsets intersect in at most one
element: two common outside branches would share a marked
four-window, impossible by uniqueness. Hence these extensions
are a packing of pairs. Each outside branch occurs at most
\(\lfloor54/4\rfloor=13\) times, since it uses four other branches
per extension without repeats. In particular at most
\(55\cdot13/5=143\) HS graphs extend the pentagon.
If equality holds, the leave graph on outside labels is
2-regular: each branch has 54 possible partner labels and
exactly \(13\cdot4\) covered partners. This is a sharp structural
condition at the cap, not a claim that an ambient Moore graph
or such a saturated packing is realizable.
