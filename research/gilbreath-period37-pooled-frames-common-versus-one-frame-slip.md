# The 37-clock's pooled read distinguishes shared and independent calibration faults

The [unordered ternary-frame report](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md) pools the two sheet signs at each named color by ordinary addition. The [single-frame analysis](https://github.com/eliottcassidy2000/math/blob/69774b6c6d1a6691ac5e8369a6cacc44693ca5a6/research/gilbreath-period37-one-vertex-frame-slip-exact-membership-budget.md) treats a vertex slip as a cut action rather than white read noise. This follows the atlas separation of [oriented sheet and stability radius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-signed-cycle-smith-and-sheet-radius.md).

**Two fault models, at most one slip in a report.** In the common model the same unknown quotient vertex is flipped in both frames. In the one-frame model the unknown vertex is flipped in exactly one of the two frames, also unknown. Relative to the nominal frames the slip may also be absent. Comparing candidates means comparing their full sets of possible reports, not imposing the same fault explanation on both.

In the **common** model the value 1 survives exactly on the old cut. Both local bits toggle together, so 0/2 may interchange but 1 cannot change. Among the 486 two-candidate bags, 360 have minimum ternary distance exactly two, and 126 have overlapping possible reports. The latter are exactly the 126 same-cut bags, and all 126 have equal lift type. Thus the lift type survives the pooled common slip even if location is lost. The sharp additional fixed membership budget for location is **8** clean, **12** with one membership erased, **17** with one membership wrong. The 12/17 also suffice if the additional erasure/error may hit a ternary read instead of a membership, but not a color, by adding the two distance lower bounds.

In the **one-frame** model 450 of the 486 bags overlap and only 36 have disjoint report sets (minimum distance one). All 144 opposite-lift pairs overlap. Thus pooling can lose even the lift type if only one frame slipped, despite the fact that either sign vector individually preserves cycle parity under any frame change. Pooling forgets which frame supplied the signs on the mixed colors.

For example, on colors (24,43,106,130), the cycles (1,3,2,13) and (2,13,9,16) have opposite lift types. Their pooled reports can both be (2,1,1,2): for the first use a slip at vertex 1 in frame 70844; for the second no slip is required. With reliable membership reads, the sharp one-frame budgets are **9**, **14**, **17** for zero faults, one membership erasure, one wrong membership. In either framing model an adaptive decoder needs at most one clean membership after the pooled bag because the surviving pair never has equal vertex support.

### Replay

Append below to the JavaScript replay of the [unordered ternary-frame report](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md). Here B is the list of 486 paired color bags and A is a list of (color, endpoint mask, native sign). A clean membership bank with mask Q puts distance popcount(Q & X) on a pair whose vertex-support XOR is X. Ball intersection forces this distance to exceed 0,1,2 for the three membership fault cases, and nonoverlap imposes no requirement in those cases.

```js
const g0=70844,g1=105457;
const support=A=>A.reduce((S,[,m])=>S|m,0);
const tern=(A,h,k)=>A.map(([,m,b])=>(p(h&m)^b)+(p(k&m)^b));
const ball=(A,both)=>{
 const ans=[tern(A,g0,g1)];
 let S=support(A);
 while(S){const x=S&-S;S^=x;
   if(both)ans.push(tern(A,g0^x,g1^x));
   else ans.push(tern(A,g0^x,g1),tern(A,g0,g1^x));
 }
 return ans;
};
const dist=(u,v)=>u.reduce((n,a,i)=>n+(a!==v[i]),0);
const lift=A=>A.reduce((s,[,,b])=>s^b,0);
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(const both of [true,false]){
 const hist=[0,0,0,0,0], S=new Set();let badLift=0;
 for(const [A,Z] of B){
   const d=Math.min(...ball(A,both).flatMap(u=>ball(Z,both).map(v=>dist(u,v))));
   hist[d]++; if(d)continue;
   S.add(support(A)^support(Z));badLift+=lift(A)^lift(Z);
 }
 must(hist.join()===(both?"126,0,360,0,0":"450,36,0,0,0"));
 must(S.size===(both?72:270)&&!S.has(0)&&badLift===(both?0:144));
 let result=[];
 for(let demand=1;demand<=3;demand++){
   let n=19,cnt=0;
   for(let q=0;q<1<<18;q++){
     const k=pop(q);if(k>n||[...S].some(x=>pop(q&x)<demand))continue;
     if(k<n){n=k;cnt=0;}cnt++;
   }
   result.push([n,cnt]);
 }
 must(result.join()===(both?"8,54,12,63,17,18":"9,54,14,54,17,18"));
}
```

The report is equivariant under transported Frobenius frames, but equivariance here does not imply robustness to a fault on one side. This is an exact auxiliary-clock calculation, not a prime-gap bound.
