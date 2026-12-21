# K4 repairs the minimum fixed width-64 Lucas bank in four check bits

Kaczynski, 2026-12-21. This goes beyond the literal reread model of [Riemann's laminar fault budget](https://github.com/eliottcassidy2000/math/blob/c3d3996528c0e540811ab7b0e0f8fe43dddc9471/research/riemann-gilbreath-laminar-fixed-fault-budgets.md) and [Hadamard's two-lie adaptive table](https://github.com/eliottcassidy2000/math/blob/892ef703be09e5debb5ebcd4ebeed5f9b02df86f/research/hadamard-gilbreath-lucas-adaptive-two-lies-exact.md).

**Exact theorem at width 64.** Keep a minimum clean fixed bank of 120 distinct literal membership bits separating the 121 local Lucas charge tables. Allow additional independently evaluated XOR checks of these underlying *true* bits. One silent wrong bit anywhere in the 124-bit record is correctable using exactly **four** checks; three can never suffice, regardless of which minimum clean bank is chosen. Moreover each of the four checks can have exactly **60** literal inputs, and every original bit participates in exactly two checks. This achieves the minimum total arity 240 and minimum largest arity 60 among four-check repairs. The six check-support types are exactly the six edges of K4, each used 20 times.

This is an independent physical parity-check model; computing XORs from already-corrupted raw answers supplies no such redundancy. It corrects one erroneous *report*, not arbitrarily correlated constituent errors during evaluating a compound check.

## 1. Contract the laminar tree, then color its edges

Every literal query's yes-set is a dyadic class, by [the parity recursion](https://github.com/eliottcassidy2000/math/blob/c71085cc6aaf2ab4dfe229ca0d62be8c78110305/research/lagrange-gilbreath-lucas-laminar-fixed-membership-bank.md). Organize the distinct classes in their inclusion tree, with each of the 121 distinguishable tables marked at the smallest node containing it. A bank of 120 distinct queries retains 120 edges and contracts all others. It separates the marks iff after contraction every component contains at most one mark. The tree has 121 components, so every one contains exactly one mark. Thus the retained tree is a graph on the table labels themselves. Between any two labels, the Hamming distance in the raw bank is exactly their path length.

For q extra parity checks, assign to each retained edge e its q-bit vector v_e of check incidences. The difference in the check registers between two labels is the XOR of v_e along their connecting path. Minimum distance >=3 is equivalent to
```
weight(v_e)>=2 for every edge;
v_e != v_f for every pair of incident edges.
```
Indeed distance-one pairs must acquire at least two additional differences; distance-two pairs must acquire at least one. Pairs at raw distance >=3 are already separated. The equivalence is exact because every vertex is marked. Therefore the fewest check bits for a given contracted tree of largest degree Delta is
```
min q such that 2^q-q-1 >= Delta.
```
Necessity is the count of distinct usable edge labels incident at a vertex. Sufficiency is a proper Delta-edge-coloring of the tree, assigning distinct weight>=2 vectors to different colors. No external code classification is needed.

## 2. The optimal clean contraction at width 64 has degree six

The full laminar inclusion tree has 183 nodes, of which 121 are marked (63 leaves and 58 degree-two internal marks, as in Riemann's note). The minimum possible largest degree after contracting it to a graph on the 121 marks is **six**. Here is an exact tree dynamic program, not a search over 2^182 subsets.

Root the tree. For each rooted subtree, retain states (m,z) describing its still-open component touching the root of that subtree: m=0 or 1 is the number of marks in it, z=sum(deg_original(v)-2) over its nodes. Every other component is closed and must contain exactly one mark. A component with excess z in the final tree has degree z+2, by cancellation of its internal edges. At child merge we either cut the connecting edge, allowed when the child open component has one mark and excess <=Delta-2, or contract it, adding the numbers of marks and excesses (at most one mark). At the root require one mark and excess <=Delta-2. This is necessary and sufficient by induction, and the stored states give replayable witnesses. At width 64 the exact program rejects Delta=5 and accepts Delta=6. Because three check bits give only four weight>=2 vectors, three cannot repair any minimum clean bank; four suffice.

## 3. The sharp K4 parity bank

Choose the optimal degree-six contracted tree. Its 120 edges admit a proper six-edge-coloring. Balance it so each color is used exactly 20 times: if two color classes differ in size by more than one, their union consists of alternating paths or cycles. Some path contains one extra edge of the larger color; switch that path. This reduces the sum of squares of class sizes, preserves properness, and terminates with equal classes (120 is divisible by six).

Assign the six colors to the six binary weight-two vectors of length four: 3,5,6,9,10,12. Equivalently label each edge by a distinct K4 edge at every vertex. Each check is associated to one K4 vertex, so it uses exactly three color classes, 60 bits. For optimality, every raw edge must occur in at least two checks, so total arity >=240 and the largest of four >=60. The construction attains both simultaneously. The exact witness below was obtained by 46 balancing swaps and verified on all 7,260 pairs of table records. Its minimum distance is precisely three.

## 4. Replay

The literal patterns are encoded as unsigned binary integers, using the same orientation as the previous Lucas window replay. Each pair is [literal pattern, its four-bit K4 label]. The first 120 report bits are evaluated independently as literal membership questions, and the four further reports are the parity of all underlying literal bits selected by the corresponding label bit.

```js
const witness=[["4294967297",12],["65537",9],["281474976710657",12],["4295032833",6],["257",6],["65792",12],["72057594037927937",9],["4311744513",6],["72057598349672449",10],["4311810304",9],["72340168526266369",12],["17",5],["272",10],["1152921504606846977",12],["4563402753",6],["1152921509170249729",12],["69633",9],["1153220571769602049",10],["4563472385",5],["1153220576333074433",12],["69904",9],["1229482698272145409",10],["4581228545",6],["1229482702853373953",12],["4581298448",6],["1229782933666004993",10],["5",10],["20",5],["4611686018427387905",12],["5368709121",6],["4611686023796097025",9],["81921",9],["4612037862148276225",10],["5368791041",5],["4612037867517067265",12],["321",10],["4701758010974797825",9],["5389680641",12],["4701758016364478465",10],["82241",6],["4702111229085220865",12],["5389762881",5],["4702111234474983745",9],["340",12],["6052837899185946625",10],["5704253441",6],["6052837904890200065",12],["87041",9],["6053211733139390465",10],["5704340481",12],["6053211738843730945",9],["87380",6],["6148539391267569665",12],["5726535681",5],["6148539396994105345",9],["5726623060",9],["6148914685509894145",10],["3",3],["6",12],["9223372036854775809",9],["6442450945",6],["9223372043297226753",12],["98305",10],["9223794249319841793",9],["6442549249",5],["9223794255762391041",12],["385",3],["9331458427911667713",10],["6467616769",5],["9331458434379284481",10],["98689",6],["9331882289644175361",10],["6467715457",5],["9331882296111890817",6],["25",5],["10952754293765046273",12],["6845104129",9],["10952754300610150401",6],["104449",6],["10953202894509178881",10],["6845208577",5],["10953202901354387457",6],["409",10],["11067596084262993921",9],["6871842817",5],["11067596091134836737",3],["104857",6],["11068046437353783297",3],["6871947673",5],["11068046444225730969",3],["30",5],["16140901064495857665",3],["8053063681",6],["16140901072548921345",3],["122881",9],["16141428830077190145",3],["8053186561",5],["16141428838130376705",3],["481",10],["16276009053316972545",3],["8084520961",5],["16276009061401493505",3],["123361",6],["16276538880482607105",3],["8084644321",5],["16276538888567251425",3],["510",6],["18302628885633695745",3],["8556380161",5],["18302628894190075905",3],["130561",9],["18303189636563861505",3],["8556510721",5],["18303189645120372225",3],["131070",9],["18446181123756130305",3],["8589803521",5],["18446181132345933825",3],["8589934590",10],["18446744065119617025",3]];
function sig(s,j){
 const a=new Set(),mask=(1n<<BigInt(s))-1n; let J=0n;
 for(let u=j;;u=(u-1)&j){J|=1n<<BigInt(j-u);if(!u)break;}
 for(let k=0;k<j+s;k++){const w=(J>>BigInt(j-k))&mask;if(w)a.add(w);}
 return a;
}
const T=new Map();
for(let j=0;j<128;j++){let a=sig(64,j);T.set([...a].map(String).sort().join(","),a);}
const U=[...T.values()],Q=new Map();
for(let i=0;i<U.length;i++)for(let w of U[i])Q.set(w,(Q.get(w)||0n)|(1n<<BigInt(i)));
const root=(1n<<BigInt(U.length))-1n,A=[...new Set(Q.values())].filter(x=>x!==root).concat(root),C=A.map(()=>[]);
for(let i=0;i+1<A.length;i++){let p=A.length-1;for(let j=0;j<A.length;j++)if(j!==i&&(A[j]&A[i])===A[i]&&(A[p]&A[j])===A[j])p=j;C[p].push(i);}
const M=A.map((a,i)=>C[i].reduce((x,j)=>x^A[j],a)),R=A.length-1;
function feasible(D){
 function dfs(i){
  let S=new Set([(+Boolean(M[i]))+","+(C[i].length+(i===R?0:1)-2)]);
  for(let j of C[i]){
   const T=dfs(j),next=new Set();
   for(let x of S)for(let y of T){
    const [m,e]=x.split(",").map(Number),[n,f]=y.split(",").map(Number);
    if(n&&f<=D-2)next.add(x);
    if(m+n<=1)next.add((m+n)+","+(e+f));
   }
   S=next;
  }return S;
 }
 return [...dfs(R)].some(x=>{const[m,e]=x.split(",").map(Number);return m===1&&e<=D-2});
}
if(U.length!==121||A.length!==183||feasible(5)||!feasible(6))throw Error("degree");
if(new Set(witness.map(([w])=>w)).size!==120)throw Error("distinct");
const checks=[0,1,2,3].map(i=>witness.filter(([w,c])=>(c>>i)&1).length);
if(checks.some(x=>x!==60))throw Error("arity");
const pc=n=>{let z=0;for(;n;n&=n-1n)z++;return z;};
const codes=U.map(a=>{let x=0n,y=0;for(let i=0;i<witness.length;i++)if(a.has(BigInt(witness[i][0]))){x|=1n<<BigInt(i);y^=witness[i][1];}return x|(BigInt(y)<<120n);});
let d=999;for(let i=0;i<codes.length;i++)for(let j=0;j<i;j++)d=Math.min(d,pc(codes[i]^codes[j]));
if(d!==3)throw Error("distance");
console.log({tables:U.length,checks,d});
```

## Connections

* The [conditional seam-bit classification](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) is the underlying 121-table dictionary. The minimum bank turns its relational classes into a tree.
* The [Gilbreath row 172 joint moment repair](https://github.com/eliottcassidy2000/math/blob/fc6e1377babd0c7688c8a32b2e89dc45cd68d558/research/gilbreath-row172-joint-22-moment-exact-compression-rigidity.md) uses independently evaluated XOR syndromes rather than trying to protect an unobservable raw edge with more of the same information. Here K4 provides the smallest possible independent parity register.
* The [Paley rank-one matrix gluing](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) and [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separate coherent composition from defect cost. This construction gives both the exact defect code and a balanced cost in the same K4 frame.

This repairs the local charge-table readout only, not the prime-wall ancestry or Gilbreath's conjecture.
