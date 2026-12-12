# A role swap on an actual Darby edge: two forward-cone triangles sharing an edge

2026-12-12. The [external proof-intake audit](lagrange_external_erdos_drop_proof_intake_and_584_matrix_gate_20261212.md) asked to verify a shared edge's **roles** before trying to couple its random labels. This note gives an actual ordinal witness, not just an abstract diamond: in Darby's Γ₁ there are induced edges A→B, A→C, B→C, B→D, C→D, and no A–D edge. Thus **the very same B→C edge is a base edge in A's forward cone but a spoke in B's forward cone**. This makes no claim that either triangle has been embedded in an arbitrarily large cone with the shared vertices fixed.

## Source and exact invariant

Use the [countdown-controlled three-vertex lift](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a) in the actual host G_(ω³). In its marked-word notation B is a box mark, T a triangle mark and u an ordinary mark. Write E(p,k) for the three interior runs of the outside vertex:
`u^k, u^p T u^p, u^k`.
The lift with parameters p>q≥0 and k≥1 gives A→B with E(p,k), and A→C,B→C with E(q,p−q). The proof uses uninterrupted exterior padding, not the assertion that arbitrary abstract marked words are valid ordinal vertices.

We glue a second lift with outside vertex B, middle C, new vertex D, and parameters (q,q′,p−q), with p>q>q′≥0, k≥1. Its upper read E(q,p−q) must agree with the **same exact** B→C interior word in the first lift. The two other reads are E(q′,q−q′).

## Legal shared schedule

In the first lift label its seven C-box batches C_0,…,C_6 in chronological order. Removing A, the B,C pair has four C runs: C_0; C_1; C_2; and the combined C_3 C_4 C_5 C_6. Between them B reads u^(p−q), u^q T u^q, u^(p−q). This is the pairwise projection that must be preserved.

1. Extend the **second C batch C_1 only**: after its box prepare a legal C countdown, and give C the exact active segment u^q T u^q there. C pauses after it. This added C itinerary does not change the first triangle, whose inner-vertex runs only require a box and whose outer A and B itineraries were unchanged. In the second lift C now has exactly the required role of the middle vertex: C_0 is its first exterior box, C_1 starts its second exterior box and prepares the itinerary, C_2 finishes the active block, and C_3 through C_6 complete the final exterior batch.
2. Put the first four D-box batches around the active C segment, just as the inner word in the three-vertex lift: split C at q−q′, then its central u^q′ T u^q′, then the last q−q′ ordinary labels. The D boxes precede, bracket and follow these three pieces. C can pause at each such cut.
3. Put the final three D-box batches inside and just after B's central u^q T u^q piece: split it into the same three pieces and insert one D box after each. When A is deleted, this is precisely the second triangle schedule. The two original B pre-boxes project to its new leading exterior batch, and its two closing boxes project to its new final exterior batch.

This refines two existing valid countdown controls into one. B's original active segment and rank itinerary did not change. C completes one ω² block in C_0 and one in C_1 before its prepared active block; C_2 finishes that active block, and C_3 through C_6 can each complete whole remaining blocks, the last absorbing the surplus. D uses the standard seven boxed batches of the controller. A has the original independent itinerary. At every selector choose larger fresh labels and spend the surplus in the designated batch before the next exact-count segment. Thus every pause or padding occurs in one of the runs allowed by **both** triangle reads, and all four ordinal vertices exist on one global increasing label schedule.

Finally D occurs entirely between the initial A segment u^k and A's next segment u^(p−q). The A,D interleaving has only three runs, so cannot be an edge. The witness is an induced diamond with a marked role switch. For example parameters (p,q,q′,k)=(2,1,0,1) give a staircase of reads E(2,1), E(1,1), E(0,1). This is the exact overlap phenomenon that independent local palettes ignore.

## Negative control and scope

Treating the two occurrences of B→C as independent at 28/43 retention would make their indicators disagree with probability 2·(28/43)·(15/43)=840/1849, so independent sampling of two cone palettes is not a glue on this actual witness. Conversely this one edge can always be coupled when its two marginal laws agree: sample its bit once, then sample each side given that bit. Therefore **the diamond is not a global obstruction**. The next test is a cyclic family of shared edges, where conditioning separately on each common bit need not reconcile their joint law. The [unrestricted isolated-cone result](https://github.com/eliottcassidy2000/math/commit/aebac381ddb2426a5e0f85eda8bea6442a33062f) remains distinct from a palette on all of Darby Γ₁, and Erdős #592 is open.

## Replay of the marked overlap

The script checks all twelve ordered pair projections per schedule and validates the exact three interior counts, not only the existence of a triangle. It is a finite supplementary check of the marked combinatorics; legality of the ordinal padding is the symbolic argument above.

```js
function words(p,q,k,q2){
 const d=p-q,h=q-q2,X=[];
 const out=(i,t,n=1)=>{for(let j=0;j<n;j++)X.push([i,t]);};
 const cut=(i,j,outer,inner)=>{
  out(j,"B");out(i,"u",outer);out(j,"B");
  out(i,"u",inner);out(i,"T");out(i,"u",inner);
  out(j,"B");out(i,"u",outer);out(j,"B");
 };
 out(0,"B");out(1,"B");out(0,"u",k);out(1,"B");
 out(2,"B");out(1,"u",d);
 out(2,"B");cut(2,3,h,q2);
 out(1,"u",h);out(3,"B");
 out(1,"u",q2);out(1,"T");out(1,"u",q2);
 out(3,"B");out(1,"u",h);out(3,"B");
 out(2,"B");out(1,"u",d);out(2,"B");
 out(0,"u",d);out(2,"B");
 out(0,"u",q);out(0,"T");out(0,"u",q);
 out(2,"B");out(0,"u",d);out(2,"B");
 out(1,"B");out(0,"u",k);out(1,"B");out(0,"B");
 return X;
}
function signature(W,a,b){
 const R=[];
 for(const [i,t] of W)if(i===a||i===b){
  if(!R.length||R.at(-1)[0]!==i)R.push([i,""]);
  R.at(-1)[1]+=t;
 }
 if(R.length!==9||R[0][0]!==a)return null;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=R;
 if(![a0,a4,b0,b1,b2,b3].every(x=>x.includes("B"))||
    ![a1,a3].every(x=>/^u+$/.test(x))||!a2.includes("T")||a2.includes("B"))return null;
 return [a1,a2,a3];
}
const E=(p,k)=>["u".repeat(k),"u".repeat(p)+"T"+"u".repeat(p),"u".repeat(k)].join(",");
let tests=0;
for(let p=2;p<=13;p++)for(let q=1;q<p;q++)for(let k=1;k<=5;k++)for(let q2=0;q2<q;q2++){
 const W=words(p,q,k,q2),d=p-q,h=q-q2;
 const exp={"0,1":E(p,k),"0,2":E(q,d),"1,2":E(q,d),"1,3":E(q2,h),"2,3":E(q2,h)};
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==b){
  const actual=signature(W,a,b)?.join(",");
  if(actual!==exp[a+","+b])throw Error(JSON.stringify([p,q,k,q2,a,b,actual,exp[a+","+b]]));
  tests++;
 }
}
console.log(tests);
```
