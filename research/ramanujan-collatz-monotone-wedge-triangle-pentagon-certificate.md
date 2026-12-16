# A Collatz wedge has two tests: carry coherence and ordered descent

The [growing tournament wedge](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) treats free chords as branch slots. The [one-eighth table](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) is a separate chart of the same triangular shape; its actual signed table update is M↦3^p(M+ε)/2. The September [pentagon archive](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) keeps affine carries as cocycles and distinguishes their consistency from orbit contraction. Here is an exact check that fits all three charts.

## A wedge of comparisons, not only a wedge of bits

Let F_i be the affine map obtained by taking the first i shortcut steps of a chosen legal itinerary, with F_0=identity. The multiplication chart stores a pair (a,b) for the affine map t↦a t+b rather than its residue or branch bit. Products are upper-triangular matrix products, so (a,b) times (c,d) is (ac,ad+b). Put the independently claimed interval transport for positions i<j in the corresponding chord, and use inverse transport when traversing an edge backward.

On the complete order-v address graph, a root at position 0 gives precisely **binom(v−1,2) triangle checks**. Require G_ij G_0i=G_0j on each nonroot pair; this proves every longer comparison is path-independent, even in a noncommutative label group. There are exactly as many checks as free chords in the old fixed-path wedge, but the labels and the spanning tree have changed: this is an affine checksum, not an injection of rational labels into binary orientations. The lower bound applies even to arbitrary whole-cycle tests: restrict labels to the additive group of rational translations, fix the spanning tree to identity, and fewer scalar loop equations leave a nonzero edge assignment undetected.

The **same** test has a girth-five version. Write the Petersen graph with outer vertices u_i and inner vertices v_i, indices mod 5, outer edges u_i u_(i+1), spokes u_i v_i, and inner edges v_i v_(i+2). Take all five spokes and the four outer edges along u_0,u_1,u_2,u_3,u_4 as a tree. The following **six pentagons are necessary and sufficient in number**:
1. The outer pentagon.
2. For i=0,…,4, use v_i, u_i, u_(i+1), u_(i+2), v_(i+2), then back to v_i.

After changing frames at vertices to make all tree edges identity, the outer check fixes the omitted outer edge. Each of the five remaining checks then fixes its own inner edge, with no commutativity needed. The rank lower bound is 15−10+1=6, by restricting to translations as above. On the degree-two Moore graph C5 just the outer check remains. On the degree-three Moore graph Petersen the additional five check the inner chords. A triangle-only test on Petersen sees none of these ambiguities. This is a cycle-check construction, not the induced-cycle graph operator in [Gervacio–Maehara–Ramos, Definition 2.1](https://arxiv.org/html/2604.18984v1#S2), and not a claim that a Collatz orbit traces a Petersen pentagon.

## The independent ordered check

Write the final transport in the integer-height chart as (A x+B)/D, with A=3^s, D=2^t, B≥0. In the signed table chart convert M=4x+ε back to the **same** height x, not to another residue representative. For the parity cylinder of the word, intersect any named wheel constraints and any lower bound x≥2; let r be the least positive allowed start in that intersection. The transport certifies strict descent of **every** start in that cylinder precisely when
```
D>A and (D−A)r−B>0 .
```
Necessity follows by testing r; sufficiency follows by monotonicity of the slack. For a *particular marked x* use its own x, not the least representative of a different chart. Equivalently retain the signed integer slack as a last scalar, in addition to the exact compatible transports. This test is an endpoint certificate; it need not identify the first retreat. In the underlying parity chart the existence and uniqueness of the residue modulo 2^t is the solenoidal parity-vector correspondence of [Bernstein–Lagarias, equations (1.5)–(1.6)](https://websites.umich.edu/lagarias/doc/bernstein.pdf), not a claim about the ordinary positive order.

For a counterexample to confusing the two tests, start at 31. Five legal odd shortcut steps lead to 242, and every exact affine comparison can be made coherent: simply set G_uv=P_v P_u^{-1} from the chosen vertex frames. More generally every odd modulus M and residue a mod M have positive representatives n≡a (mod M), n≡−1 (mod 2^t). All first t steps are odd and increase. Thus no fixed-depth triangle or pentagon construction, even with perfectly honest labels and full odd-wheel reads, forces descent on every positive start.

## Next use

Try a proof DAG that reuses checked interval transports, with radix refinement allowed only when the marked source class is carried unchanged and terminal certificates include their ordered slack. The smallest surviving-start envelope in the [27 atlas](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/COLLATZ-27-RECORD-BASIS-AND-OFF-DIAGONAL-POWERS.md) gives the exact target: push that envelope to infinity. The wedge provides a verifiable transport language, not a reason that this happens.

## Replay of the six checks and the rising example

```js
const edge=(a,b)=>[a,b].sort().join(":");
const u=i=>"u"+(i%5),v=i=>"v"+(i%5);
const known=new Set();
for(let i=0;i<5;i++){
 known.add(edge(u(i),v(i)));
 if(i<4)known.add(edge(u(i),u(i+1)));
}
const loops=[[0,1,2,3,4].map(u),...Array.from({length:5},(_,i)=>[v(i),u(i),u(i+1),u(i+2),v(i+2)])];
for(const c of loops){
 const missing=c.map((x,j)=>edge(x,c[(j+1)%c.length])).filter(e=>!known.has(e));
 if(missing.length!==1)throw [c,missing];
 known.add(missing[0]);
}
if(known.size!==15)throw known.size;
let x=31n;
for(let i=0;i<5;i++){
 if(!(x&1n))throw x;
 x=(3n*x+1n)/2n;
}
if(x!==242n)throw x;
```
