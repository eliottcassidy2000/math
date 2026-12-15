# Which two tournament arcs select all four classes?

In the labeled four-vertex tournament cube, a two-dimensional face consists of independently flipping two named arcs, leaving four arcs fixed. It sees all four ordinary isomorphism classes **if and only if** the two names are disjoint and the fixed 2-by-2 crossing board between the two pairs has odd orientation parity (relative to one uniform direction between pairs). Consequently exactly 24 of the 240 square faces are full selectors: eight for each of three ways of splitting into pairs.

**Adjacent named arcs are impossible.** Write x for their shared vertex. The other triple is fixed. If that triple is cyclic there is no transitive corner. Otherwise order it u→v→w, with u→w. To produce a source attached to a cycle, the source has to be u, because x being source would leave the fixed triple transitive; on the remaining triple the arrows must give x→v→w→x. Thus x's outgoing mask to u,v,w is (0,1,0). To produce a sink attached to a cycle, analogously the mask must be (1,0,1). These differ in all three positions, but only two are variable.

**Disjoint names.** If the crossing board is constant, both pairs are ordered uniformly and every corner is transitive. If it has two reversals in the same row or column, there are two vertices of one pair with identical cross-neighborhoods, so swapping them identifies the two settings of that internal edge. If the two reversals are diagonal, every vertex has exactly one cross win, and after either internal setting all scores are 1 or 2: only the strong class occurs. With odd parity, swapping endpoints of each pair and taking full converse reduces to one exceptional crossing. For example fix 2→0 and all other crosses from {0,1} to {2,3}; the named arcs are 01 and 23. Starting with the two forward choices, the four corners (none, first, second, both) are the sink+cycle, transitive, strong, and source+cycle classes. This also shows that, up to an offset from the fixed board, **self-converse versus not is the XOR of the two orientation bits**. The two full classes within either coarse value are not interchangeable.

## A toothpick family, with the contact marks carried along

Use the [classical geometric toothpick archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_joint_parity_20261102/toothpick.md) and [Applegate–Pol–Sloane](https://arxiv.org/abs/1004.3036). Each newborn stick has one birth parent. Give each stick two **tagged formal endpoints**, and make their internal direction the stick's bit. On every parent–child contact put a fixed odd crossing board, choosing an order of the two sticks; noncontact cross-arcs can be arbitrary. This constructs one tournament on all tagged endpoints at every finite stage and is compatible under induction: existing boards never change. It neither identifies touching physical points nor asserts a tournament-count recurrence for the classical toothpick set.

Observe only the induced four-vertex class of each parent–child contact. After decoding the fixed crossing chart, a report gives both endpoint bits. Thus the complete report is realizable iff all reports touching any one stick agree on its bit. On any finite connected contact graph with at least one edge this gives 2^n full reports on n sticks. Keep instead the *self-converse bit* of each report, subtracting the chart's fixed offset. Then the reports are the edge XORs of the stick bits. They are realizable iff every cycle has zero total XOR, and they forget exactly a simultaneous complement on each component. On the classical birth tree every binary edge word is allowed, with just two global lifts. A marked seed bit repairs the loss without caring how large the stage is.

This gives a concrete counterpart to the shore-versus-partner distinction: observe a transported bit on one stick and put an independent fair mask on its neighboring stick. The four-class chart retains the transported bit exactly; the self-converse bit is uniform regardless of its bias. It hides even an alternating signal, not merely a small signal. Conversely, if the neighboring stick direction is marked, the one coarse bit suffices. An endpoint transposition moves the unique exceptional cross to another location, changing precisely two cross arcs; this is a local relabeling cost, not a claim about global Chan–Pak bounds.

```js
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const ty=m=>{let d=[0,0,0,0];edges.forEach(([a,b],i)=>d[(m>>i)&1?b:a]++);return d.sort().join("");};
const by={};let masks=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let m=0;m<64;m++)if(!(m&((1<<a)|(1<<b)))){
 const f=[m,m^(1<<a),m^(1<<b),m^((1<<a)|(1<<b))].map(ty);if(new Set(f).size===4){let key=edges[a].some(x=>edges[b].includes(x))?"adj":"disjoint";(by[key]??=[]).push([a,b,m,f]);}}
for(let lead=0;lead<8;lead++)for(let in02=0;in02<2;in02++){
 let m=(lead&1)|((lead&2)<<2)|((lead&4)<<3)|(in02<<1);
 masks.push([lead,in02,[0,4,16,20].map(j=>ty(m^j))]);}

if(Object.keys(by).join()!=="disjoint"||by.disjoint.length!==24)throw Error("selector count");
for(const [a,b,m] of by.disjoint){
 let cross=edges.map((e,k)=>k===a||k===b?0:((m>>k)&1)^(e[0]===edges[b][0]||e[0]===edges[b][1]?1:0));
 if(cross.reduce((r,s)=>r^s)!==1)throw Error("cross parity");
}
console.log("240 square faces checked, 24 full selectors.");
```
