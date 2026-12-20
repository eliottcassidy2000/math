# On the Brier 240-board, six new guards can restore the old mark

Keep the fifteen old phases fixed as in the [binary-refinement template](https://github.com/eliottcassidy2000/math/blob/f83cfebb29bf914e5f11570fe283b7680be0afee/research/shannon-brier240-single-binary-refinement.md), and assign phases to **all six** named new primes. Exactly **4,504** assignments cover both signs. In **4,456** of them, the old prime 61681 is redundant, and each of these assignments contains one of [Euler's five-new-guard repairs](https://github.com/eliottcassidy2000/math/blob/286061154859b816a896262c124a9a04c017d9bc/research/euler-brier240-minimal-repair-factorization.md). The other **48** assignments require all six new guards *and* 61681. Thus redundancy in [the sharp nineteen-guard construction](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) is a property of the minimum repair, not a property of every possible completed assignment.

The old prime's only exclusive signed cells are four minus cells: 47, 87, 167, 207. In the exceptional assignments exactly one survives exclusively: it is **207** when the order-16 minus phase is 7, and **87** when that phase is 15 (24 assignments apiece).

## Why the two kinds occur

The holes of the fifteen old guards are ten minus cells and two plus cells. As in Euler's proof, no new guard can hit both kinds of hole, by reduction modulo 8. Three minus and two plus are necessary.

- **Contains a five-new repair.** The order-16 and both order-48 guards handle minus. There are four choices for their marked assignment; among the three large orders (80,240,240), two cover plus holes 78 and 198. Starting with the 24 minimal new assignments, extend each by an arbitrary phase for its missing prime. The raw count is 8(80+240+240)=4,480. Exactly 24 full assignments were counted twice: for each of the four minus assignments, all three large guards can choose one of the two plus holes in 2³−2=6 surjective ways. This gives 4,456 different assignments. Each already drops 61681 in the contained five-new repair.
- **Does not contain a five-new repair.** All six are essential to filling the old holes, so four hit minus and two hit plus. Without order 16, four minus guards can cover at most 3+3+2+1=9 cells, so order 16 is used. Its chosen phase is 7 or 15; the opposite row has five cells split 3+2 modulo 48. At least one order-48 guard must go to plus. Indeed, if both went to minus, using both on the same row residue cannot help; using both distinct residues in the uncovered row would already give a five-new repair. With just one order-48 on minus, it must hit the triple: the remaining two large guards cannot cover three holes whose pairwise differences are divisible by 48, since no pair in that triple is congruent modulo 80 or 240. Then the two uncovered minus cells are {63,159} or {39,183}; each large guard hits at most one of them. Count two choices for order 16, two for which order-48 guard goes to plus, two for which plus hole it takes, three for the large guard covering the other plus hole, and two for assigning the remaining large guards to the minus pair. These are 48 distinct assignments.

For phase 7, order 16 hits exclusive cells 87 and 167, and the order-48 minus phase 47 hits exclusive cell 47. The two remaining large minus guards have phases forced by 63 and 159, so neither hits 207, and the plus guards cannot hit it modulo 8. For phase 15 the same argument covers 47,207 by order 16 and 167 by order-48 minus phase 23; neither of the large guards forced by 39 and 183 hits 87. This proves the exact missing-cell split without treating any phase mask as an unlabeled set of cardinalities.

## Small exact check

Index signed cells by e for minus and 240+e for plus. Only the 12 holes and the 4 cells exclusive to 61681 need be tracked, because other old coverage never changes. Count all six phase choices, including phases that hit none of these cells, with their multiplicities.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const F=[];
for(let k=0;k<480;k++){
 const n=k%240,s=k<240?2:3;
 const a=A.filter(r=>r[s]!==null&&n%r[1]===r[s]).map(r=>r[0]);
 if(!a.length || a.length===1&&a[0]===61681)F.push([k,a.length]);
}
const H=F.reduce((m,[,q],i)=>m|(!q?1<<i:0),0),U=(1<<F.length)-1;
let D=new Map([[0,1n]]);
for(const [,d] of B){
 const C=new Map();
 for(let r=0;r<d;r++){
  const v=F.reduce((m,[k],i)=>m|((k%240%d===(k<240?r:(r+d/2)%d))?1<<i:0),0);
  C.set(v,(C.get(v)??0n)+1n);
 }
 const E=new Map();
 for(const [m,x] of D)for(const [v,y] of C)E.set(m|v,(E.get(m|v)??0n)+x*y);
 D=E;
}
const ans=new Map([...D].filter(([m])=>(m&H)===H).map(([m,x])=>
 [F.filter(([k,q],i)=>q&&!(m>>i&1)).map(z=>z[0]).join(),String(x)]));
if(F.length!==16||ans.size!==3||ans.get("")!=="4456"||
   ans.get("87")!=="24"||ans.get("207")!=="24")throw Error([...ans]);
```

The distinction is structurally like the [marked Riesel tiling and torus seam](https://github.com/eliottcassidy2000/math/blob/31716f21c34cec6ef8462266261c9ee6f7f1221d/research/hardy-mondrian-torus-petersen-riesel-marked-covers.md): the choice seen at a marked cut can remain necessary even though the same unmarked hole count has been repaired. This is a classification in the fixed template, not a minimum for Brier numbers without these constraints.
