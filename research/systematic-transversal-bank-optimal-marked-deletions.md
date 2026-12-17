# Optimal punctures of transversal readout banks

Extend [Shannon's three-local one-flag puncture](https://github.com/eliottcassidy2000/math/blob/6a3bca087f0fd678e4e1bcb8a61011f80b0cd12e/research/gilbreath-three-local-cyclic-composite-and-one-flag-deletion.md). Work with w shores of q named flags. Retain every direct read and append linear XOR checks of fan-in ≤w. The target is readout distance k+1, not prime-gap ascent.

## One deletion at arbitrary fan-in

Suppose a transversal w-uniform linear system is k-regular: each row has one flag per shore and no pair occurs in two rows. It has qk rows. On deleting one flag v, an optimal distance-(k+1) bank exists on the remaining m=wq−1 flags, with

    m + ceil(mk/w)

reads. Unlike simply dropping affected checks, the construction changes only the rows incident with v.

Write k=aw+b, 0≤b<w. Reserve any b of its incident rows, omitting v from them. In the other aw incident rows, list each surviving shore's aw endpoints and group them into a blocks of size w **inside that shore**. The endpoint lists have no repeats because each endpoint pairs with v at most once. Thus all remaining flags recover their incidence degrees. New same-shore pairs could not have occurred in any untouched transversal row; the b reserved mixed rows only retain pairs from their own old rows. So the result is still linear. The number of check rows is qk−k+(w−1)a+b=qk−a=ceil(mk/w).

For any t changed flags, XOR parity removes at most 2 binom(t,2) from the kt incidences, by linearity. Direct reads give total weight ≥t(k+2−t)≥k+1 for 1≤t≤k; larger supports use direct reads alone. Singleton input attains k+1 and proves the incidence lower bound against *every* systematic bank of fan-in ≤w, linear or not.

Concrete full range: if q is a prime power and w≤q+1, use w distinct slopes from the finite field together with infinity as needed (at most q finite slopes). The row parameters are i,t∈F_q: at finite slope a the coordinate is i+at, and at infinity it is t. If the degree k<q is wanted, take k values of t **only using finite slopes**, or instead use k parallel classes of a transversal design from the w finite slopes on w≤q. At w=q+1 the full k=q construction still works: the infinity shore uses degree q, and so do the finite shores. More generally for w≤q, direct products of finite-field constructions give every degree k≤q whenever every prime-power factor of q is ≥w: take k parameter tuples t, with finite-slope tuples componentwise distinct. Shannon's all-q w=3 construction covers more than this field/product existence condition.

## Multiple deletions inside one shore of a full design

Assume k=q and start with a full transversal design, so every pair across shores occurs exactly once. Delete any r flags in the same shore. Do not edit any surviving row. In each of the other w−1 shores every flag has lost exactly r incidences, while no surviving flag in the punctured shore has lost one. Thus if w|q and there is an r-regular w-uniform linear system on q points, add one copy inside each other shore. This reaches the global optimum on m=wq−r flags:

    number of mixed rows = q(q−r)
    number of internal rows = (w−1)qr/w
    total rows = mq/w.

Pair overlap across the two layers is zero. Existence of the internal system follows, for example, by splitting q=wQ into w shores of size Q when Q is a finite field size with Q≥w and r≤Q. No restrictions on the positions of the deleted flags are needed.

## Two and three deletions from the 24-flag three-local board

For q=8, w=3 divisibility fails, but the residue can be handled exactly, again leaving all surviving old rows unchanged. Use the full Latin-square design. For r=2 the two unaffected shores each need 16 incidences. Keep **one** crossed pair from any removed triple, then each unaffected shore has demand degrees 1 at the designated endpoint and 2 at the other seven. Five internal triples realize precisely this list: take K₅ and remove the edges of a disjoint three-vertex path and two-vertex edge, so the remaining graph has seven edges and degree sequence (2,3,3,3,3). Label its edges by the seven degree-two flags, place each edge-label at both ends, then put the remaining degree-one flag at the one degree-two vertex. The five vertex-label sets are the desired triples, and simplicity of the graph prevents repeated pairs. The reserved crossed pair was used only in the removed triple. Total extra checks: 48+11=59, so the exact systematic read budget is **81** on 22 flags, at distance nine.

For r=3, each unaffected shore needs a 3-regular linear triple system. The eight cyclic translates of {0,1,3} modulo eight work because its six directed differences are distinct. Total extra checks: 40+16=56, so the exact budget is **77** on 21 flags. These cover arbitrary choices of up to three same-shore deletions on the 24-flag board, adjoining Shannon's one-deletion budget 85. Deletions in distinct shores create different deficits and are not covered.

## Archive draws

- [Physical deficit seam](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md): keep named rows off the seam and put only the deficit into a new graph; at q=8, r=2 this is literal dual-graph incidence.
- [Marked Artin–Hasse grade intersection](https://github.com/eliottcassidy2000/math/blob/aa9a1284b2d25cf8019d0dc133cce0e9bf92e691/research/project03-artin-hasse-generic-smith-and-grade-clearing-defect.md): do not clear the aggregate degree first and discard the coordinate deficit. Here regrouping enforces each surviving flag's exact degree, not just the number of rows.
- [Layered chess history registers](https://github.com/eliottcassidy2000/math/blob/5fca627d9c041395e556b54e697d099070eae4af/research/chess-two-knight-layered-repetition-registers.md): a physical tag separates otherwise overlapping interactions. Here the same-shore/cross-shore tag prevents old and new checks from sharing any pair; this says nothing about chess positions.

## Four-local 24-flag fixture: every single puncture costs exactly 52

[Euler's five-class bank](https://github.com/eliottcassidy2000/math/blob/a656554cf35aa5cfe2a40a9b4dd999e78e79dc20/research/gilbreath-24-flags-four-local-optimal-distance-six.md) is not assumed transversal. On deleting any one flag, the distance-six bound is still sharp: **23 direct reads + 29 checks = 52**. Here is a reproducible finite certificate. Each row of the fixture before grouping gives one parallel class. Each repair releases either no surviving row or one surviving row, in addition to dropping the five rows containing the removed flag. The replacement rows repair the exact incidences without creating any repeated pair. The proof of the bound is therefore the singleton incidence lower bound and the pair bound above. The witness search partitions a degree-deficit multiset into compatible cliques; verification does not need that search.

```js
const P=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23],[20,10,0,5,18,9,1,14,22,17,15,3,12,11,23,4,2,16,6,21,13,19,8,7],[4,10,19,3,5,16,13,9,17,12,2,20,22,6,0,14,7,21,1,11,15,23,8,18],[22,2,7,18,3,11,13,6,17,0,23,9,20,14,4,8,10,16,15,1,19,5,21,12],[8,1,22,12,18,13,0,4,2,5,15,11,3,16,7,23,9,6,20,19,21,17,10,14]];
const repairs=[{"v":0,"release":[4,5,6,7],"checks":[[3,1,5,20],[18,4,5,6],[14,6,22],[7,4,9,17],[2,10,13,23]]},{"v":1,"release":null,"checks":[[2,0,3,8],[14,11,18],[21,7,9,15],[10,12,16,22]]},{"v":2,"release":[4,5,6,7],"checks":[[22,5,11,18],[3,0,1],[21,4,6,16],[5,6,7,15],[7,12,17,20]]},{"v":3,"release":[4,5,6,7],"checks":[[16,0,7],[11,13,17,22],[15,4,6,7],[5,1,6,23],[2,4,10,19]]},{"v":4,"release":[0,1,2,3],"checks":[[7,5,6],[8,3,14,20],[11,0,12,18],[0,1,3,19],[2,10,13,23]]},{"v":5,"release":[0,1,2,3],"checks":[[6,4,7,15],[10,2,13],[1,0,2,19],[11,0,16,20],[3,9,12,21]]},{"v":6,"release":[0,1,2,3],"checks":[[5,4,7],[1,0,2,19],[9,2,3,21],[13,3,11,20],[0,14,16,22]]},{"v":7,"release":[0,1,2,3],"checks":[[6,1,4,5],[18,11,21],[22,2,13,19],[1,2,3,23],[0,3,8,16]]},{"v":8,"release":[12,13,14,15],"checks":[[4,14,15,20],[1,12,13,22],[9,7,12,15],[18,10,11],[13,14,19,23]]},{"v":9,"release":[0,1,2,3],"checks":[[10,2,13,23],[6,1,19,20],[16,0,8,11],[0,1,17],[3,5,14,18]]},{"v":10,"release":null,"checks":[[9,3,8,21],[4,1,15,19],[17,5,14],[0,11,16,20]]},{"v":11,"release":[0,1,2,3],"checks":[[5,1,2,3],[1,6,13,23],[3,0,8,21],[2,4,9,15],[7,10,12]]},{"v":12,"release":null,"checks":[[8,1,5,22],[21,4,15],[17,2,13,20],[11,14,19,23]]},{"v":13,"release":[4,5,6,7],"checks":[[19,11,14],[3,6,12,18],[0,4,7,15],[4,5,9,16],[5,6,7,8]]},{"v":14,"release":[22,17,15,3],"checks":[[0,6,12,15],[8,3,17,21],[10,13,17,22],[18,1,20],[4,9,15,22]]},{"v":15,"release":[4,5,6,7],"checks":[[3,5,8,18],[11,5,17,22],[2,13,14,23],[1,4,16],[6,7,10,12]]},{"v":16,"release":[4,5,6,7],"checks":[[3,5,7,9],[7,6,10,15],[18,17,19],[21,2,4,6],[1,5,13,23]]},{"v":17,"release":null,"checks":[[20,3,12,18],[16,19,22],[15,0,9,21],[2,10,14,23]]},{"v":18,"release":[4,5,6,7],"checks":[[0,4,7,15],[8,5,6,23],[7,2,9,14],[1,4,13,17],[16,19,22]]},{"v":19,"release":[8,9,10,11],"checks":[[4,3,9,10],[5,12,18,21],[16,8,11,17],[6,9,20],[7,8,10,13]]},{"v":20,"release":[0,1,2,3],"checks":[[10,0,2,12],[0,1,3,5],[17,6,8],[14,2,19,23],[4,9,21,22]]},{"v":21,"release":[4,5,6,7],"checks":[[12,5,6,7],[20,1,7,11],[16,2,4,6],[17,10,14],[5,19,22,23]]},{"v":22,"release":[4,5,6,7],"checks":[[2,7,14],[23,1,5,6],[4,7,15,17],[20,3,18,21],[0,6,8,12]]},{"v":23,"release":null,"checks":[[17,0,8],[7,3,9,12],[15,18,20,21],[4,11,16,22]]}];
const original=P.flatMap(C=>Array.from({length:6},(_,i)=>C.slice(4*i,4*i+4)));
const key=C=>[...C].sort((a,b)=>a-b).join(',');
for(let v=0;v<24;v++){
 const {v:u,release,checks}=repairs[v];
 if(u!==v)throw Error('wrong deleted flag');
 const old=original.filter(C=>!C.includes(v));
 if(release && old.filter(C=>key(C)===key(release)).length!==1)throw Error('release');
 const rows=old.filter(C=>!release||key(C)!==key(release)).concat(checks);
 if(rows.length!==29)throw Error('budget');
 const seen=new Set(), deg=Array(24).fill(0);
 for(const C of rows){
  if(!C.length||C.length>4||new Set(C).size!==C.length)throw Error('size');
  for(let i=0;i<C.length;i++){
   const a=C[i]; if(a<0||a>=24||a===v)throw Error('vertex');
   deg[a]++;
   for(let j=0;j<i;j++){const pair=key([a,C[j]]);if(seen.has(pair))throw Error('pair');seen.add(pair);}
  }
 }
 if(deg.some((d,i)=>d!==(i===v?0:5)))throw Error('degree');
}
```

The witness table uses no released row in five cases. For the other nineteen, exhaustive zero-release search needs only partitioning the fifteen distinct exposed flags into four compatible cliques of sizes 4,4,4,3; trying all cliques containing the least uncovered flag gives no solution. That obstruction is to the pair-simple zero-release repair of this bank, not to arbitrary nonlinear or pair-repeating repairs. [Shannon's independent two-deletion theorem](https://github.com/eliottcassidy2000/math/blob/cac9292e3e602e828871a12d8f2f2948ac8ef4da/research/gilbreath-three-local-two-flag-deletion-sharp-budget.md) has a different range (three-local, k≥9) and does not supply this four-local fixture.
