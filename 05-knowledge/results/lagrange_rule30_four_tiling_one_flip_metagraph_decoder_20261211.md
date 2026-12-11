# One endpoint flip makes the eight local Rule 30 tilings readable

2026-12-11 · Lagrange. A single ordinary A000568 class of the [eight order-four path tilings](lagrange_rule30_nested_rigid_tournament_cone_20261211.md#eight-local-tilings-and-exactly-what-fails-after-the-quotient) does not determine the local Rule 30 output. **Two ordinary class readings do suffice: read the original class and the class after reversing either end arc of the marked path.** Among the six possible individual arcs to flip, exactly the two end arcs work in this model. No individual chord flip works. If the replies are further quotiented by both switching and converse, then no fixed-mask counterfactual bank, even adaptive, can always read the output.

The path is used only to specify the physical operation. Each returned class is ordinary and unmarked. This is not an algorithm on the simple quotient adjacency alone, which does not label its incident moves by physical arc, and it does not assert that the path is intrinsically selectable on order four.

## The two-view decoder

Fix 1→2→3→4, and let the free chord bits (a,b,c) record the forward orientations of 13,14,24. The target is (f=a⊕(b∨c)). Denote the four ordinary classes by T (transitive, score multiset 0123), B (cyclic triangle over a sink, 0222), C (source over a cyclic triangle, 1113), and S (the strong class, 1122). These are the four score multisets at this order and distinguish all four ordinary classes. The readouts are
```
 input  original   reverse12   reverse34   f
 000       S           B           C       0
 001       S           T           S       1
 010       S           S           S       1
 011       B           T           S       1
 100       S           S           T       1
 101       S           C           B       0
 110       C           S           T       0
 111       T           T           T       0
```
The original class is decisive at B,C,T; on S the output is 0 precisely if reversing the first arc produces B or C, with the same rule using the last arc. The converse-folded class replies also suffice: B,C can be merged because their original ambiguity is resolved by the endpoint-flip readout (flip 12 gives T for B and S for C). For the other four individual arcs the replay gives explicit collisions (for arcs 13,14,23,24 respectively one can use 000/001, 000/010, 000/001, 001/101). Alternatively just inspect the score construction in the replay.

If the goal is to recover the full three-bit input and the original class reading must be included, at least three ordinary-class views are necessary: the original S fiber has five inputs and the second view has just four possible outcomes, even with an arbitrary fixed multi-arc reversal. Both end flips together with the original suffice, all rows in the displayed table being distinct as triples. Thus the local output is less costly than the full local configuration.

## Why switches erase a bit no later flip can restore

Converse followed by switching at the alternating vertex set {1,3} preserves all three directed path arcs. It reverses exactly chords 13 and 24, mapping (w=(a,b,c)) to (w'=(a⊕1,b,c⊕1)). This is the same fixed operation on the named vertices for every input. Both converse and switching commute with every specified set of physical arc reversals. Consequently the two inputs have identical switch-and-converse-invariant replies to **every** such counterfactual query; adaptivity cannot break an identical transcript. In particular this holds for a diamond-only reader.

On the other hand
```
 f(a,b,c) XOR f(a⊕1,b,c⊕1) = b.
```
When b=1 this hidden transformation changes the desired output. For example 010 and 111 give opposite outputs and are indistinguishable by that entire probe algebra. This is a four-vertex obstruction to replacing the local nonlinear rule by a flat switch-invariant square reading. The larger cone's diamond estimator avoids it by retaining the previous paired boundary and interpreting diamonds as time differences, not as the unmarked three-input truth table.

## Exact orientation replay

~~~js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],S=z=>{
 const d=[0,0,0,0];E.forEach(([i,j],k)=>d[(z>>k)&1?i:j]++);return d.sort().join("");
};
const Z=w=>41+2*(w>>2)+4*((w>>1)&1)+16*(w&1);
const F=w=>(w>>2)^(((w>>1)&1)|(w&1));
const good=m=>Array.from({length:8},(_,w)=>w).every(w=>Array.from({length:8},(_,u)=>u)
 .every(u=>F(u)===F(w)||S(Z(u))!==S(Z(w))||S(Z(u)^m)!==S(Z(w)^m)));
if(String([1,2,4,8,16,32].filter(good))!=="1,32")throw Error("one-edge classification");
const diamond=z=>["0222","1113"].includes(S(z));
for(let w=0;w<8;w++)for(let m=0;m<64;m++){
 if(diamond(Z(w)^m)!==diamond(Z(w^5)^m))throw Error("switch-converse");
 if((F(w)^F(w^5))!==((w>>1)&1))throw Error("defect bit");
}
~~~
