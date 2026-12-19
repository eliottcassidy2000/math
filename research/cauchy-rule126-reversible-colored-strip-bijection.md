# Reversible colored strips for Rule 126 crossing triples

The [cross-reset recurrence](https://github.com/eliottcassidy2000/math/blob/a72340d1900124f7318f8bc5ef25eff2063ff287/research/heraclitus-rule126-cross-reset-triples-total-recurrence.md) counts length-k tilings with three monomer colors and two domino colors. Here is a path-level bijection, not an enumeration/rank match: group the physical digit transitions, then fold and unfold a small collection of reversible grammar identities. It recovers the column, lag and earlier reset address from the strip. It does not assign a fixed column bit to a tile color, which [Lagrange proved cannot work](https://github.com/eliottcassidy2000/math/blob/900822cae29b78eb7cf2d16a23425201ea4045e3/research/rule126-colored-strip-local-column-obstruction.md).

## Starting automaton

Use the [physical low-digit recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/a3514941ba2c74f32781e085cd3f3090224e46bc/abstract-concepts/rule126-cross-reset-triples-total-recurrence.md): if h=2^k, the crossing is in column h+s and has earlier backward offset e, middle backward offset h+u, and final backward offset 2u−e. The accepted path reads the k digit triples of (s,u,e). The numerical times are determined by their reset block and backward offsets. Two terminally dead states are removed; remaining states lump into the following classes. Each occurrence on the right is one *separate, named* transition, even if two transitions have the same destination.
```
type   original states    accept?    outgoing types
 A       0,1,5              yes       A,A,B,C,C,D
 B       3                  no        E,E,F,F
 C       4,8                no        A,C
 D       7                  yes       G,G,H,I
 E       9,10               no        E,F
 F       11,12              no        A,B,C
 G       13,14              yes       A,C,D
 H       15                 yes       G,H
 I       16                 no        G,I
```
The initial state is type A. To retain physical transitions, sort the destinations by type, and within a repeated destination by the actual input digit triple. For a known original starting state the coarse path with those within-type indices lifts uniquely. This is a reversible quotient of accepted paths from the specified start, not an assertion that arbitrary starting states share physical columns.

## Exact grammar rewrites

Use the same letter for the language of accepted continuations of a type, 1 for the empty continuation, z for one input digit, and addition for **tagged disjoint union**. Let U be the unary chain with one word per length, with U=1+zU. Each rewrite below comes with an inverse by matching the listed destination copies in the displayed order, or by the specified loop rule.

1. **A ↔ F+G.** Map termination to G termination. Partition the six first transitions of A into the three from F and the three from G, by destination, then keep the continuation. This only distinguishes tagged copies of transitions; its inverse restores the physical choice.
2. **C ↔ E+I.** The C row is z(A+C). The two rows E+I together are z((F+G)+(E+I)). Use step 1 on the A continuation; if continuing in C instead, recursively transport the shorter continuation through E+I. Termination is never accepted in C,E,I. Each recursive use consumes one digit.
3. **H ↔ I+U.** If a path eventually leaves the H loop for G, copy the corresponding loops of I and then leave for G. Otherwise it terminates in H, and the number of loops is the unary word. Consequently D=1+z(2G+H+I) ↔ U+2I, because I=z(G+I) and 1+zU=U. Also B=2z(E+F) ↔ 2E. These reversible replacements factor by routing the tagged copies.
4. Now A=1+z(2A+B+2C+D) ↔ 1+z(2A+U+4C). Using C=z(A+C) on the two copies reached from 2A+4C in reverse gives the useful intermediate identity
```
A ↔ U+2C+2zC :
1+z(2A+U+4C) = 1+zU + 2z(A+C) + 2zC .
```
5. In U+4C keep U and two copies of C. Split the two remaining C copies by their first step into 2zA+2zC. The U+2C+2zC pieces now merge into an A by step 4 in reverse. Thus A ↔ 1+z(2A+A+2zA), or
```
A ↔ 1 + 3z A + 2z² A.
```
Interpret the three length-one choices as the monomer colors and the two length-two choices as the domino colors; recur on the strictly shorter A suffix. In the reverse direction a colored tile chooses the inverse summand and the inverse rewrites determine its physical input transitions. Auxiliary loops can be long; the proof does not claim fixed local column marks or bounded output delay. The whole strip, with no added address field, recovers the full input.

## Bijection to the ordered within-panel triples

For the [descending within-panel Gray-and-carry reader](https://github.com/eliottcassidy2000/math/blob/2c2b5f1d0106dbec9f017a72893c00bf8374bb94/research/cauchy-rule126-additive-energy-and-all-stride-triples.md), discard its dead states and call the three remaining types P,Q,R. Their languages are P=1+z(3P+2R), Q=1+z(2P+2R), R=z(Q+R). In actual mask/carry states, P consists of (0,0),(7,0), Q is (4,0), and R consists of (1,−1),(2,−1),(5,−1),(6,−1) for signs (+,+,−2) and bit order (endpoint,endpoint,middle). Accepting types are P,Q. The two-copy ambiguity at zero mask is resolved by the physical spatial Gray bit. There is a reversible P↔Q+R: the termination and first two P-continuing colors go to Q, both R-continuing colors also go to Q, and the third P-continuing color goes to R, using the same equivalence on its shorter continuation. Hence R↔zP, giving exactly the same strip grammar. Composing the two strip encodings gives a column-moving bijection between crossing triples and ordered within-panel triples at half the block width. The original columns remain decodable separately, consistent with [Weil's proof that a column-preserving identification is impossible](https://github.com/eliottcassidy2000/math/blob/1575bb27f09a12ef69d70829c2394444d7c5ae67/research/weil-rule126-panel-bijections-must-move-columns.md).

## Transition replay

The physical crossing reader below checks the accepted states and every edge multiplicity in the collapsed grammar. The rewrites are identities of named path sets, not count recurrences.
```js
function graph(){const E=[],S=[],I=new Map,idx=s=>{let key=s?.join(",")??"_";if(!I.has(key)){I.set(key,S.length);S.push(s);}return I.get(key);};idx(null);
for(let i=0;i<S.length;i++){const s=S[i],row=[];E.push(row);const [xp,up,ep,yp,C,D]=s??[0,0,0,0,0,0];for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){const z=up-e+D,y=z&1,G=xp^x;if(s&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;row.push(idx([x,u,e,y,(C+x+e)>>1,(z-y)/2]));}}
const f=S.map(s=>{if(!s)return 1;const [xp,up,ep,yp,C,D]=s,y=up+D,G=xp^1;return Number(!(C||y<0||up&&G!==0||ep&&G!==1||yp&&G!==(1^y)));});return {S,E,f};}

const g=graph();
const type=["A","A","dead","B","C","A","dead","D","C","E","E","F","F","G","G","H","I"];
const tab={A:"AABCCD",B:"EEFF",C:"AC",D:"GGHI",E:"EF",F:"ABC",G:"ACD",H:"GH",I:"GI"};
for(let i=0;i<17;i++){const x=type[i];if(x==="dead"){if(g.f[i]||g.E[i].some(j=>type[j]!=="dead"))throw Error("dead");continue;}
const a=g.E[i].map(j=>type[j]).filter(j=>j!=="dead").sort().join("");
if(a!==tab[x]||g.f[i]!==+("ADGH".includes(x)))throw Error([i,x,a,g.f[i]]);
}
console.log("all 17 state rows checked");
```

This is the single-seed Rule 126 control, not a claim about Rule 30 or the prime-2 boundary.
