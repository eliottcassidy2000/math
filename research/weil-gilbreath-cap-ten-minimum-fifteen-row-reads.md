# Fifteen row-three reads are necessary and sufficient

**Finite exact theorem.** In [Littlewood's cap-ten inverse problem](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md), fix a selected subset of the 43 entries of the prescribed third difference row and impose the wheel through 7, with no supplied span. The minimum successful fixed bank has **15** reads. This improves the [inclusion-minimal 16-read bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6b4d3587e4342d356ea4fb7dc749e7d4a0579a0c/concepts/local-update-global-read/gilbreath-frontier-sixteen-row-three-pins.md) and proves cardinality optimality for the new bank. It does not prove an adaptive minimum, a full-wheel minimum, or consecutive-prime realizability.

A working zero-based bank is `2,3,7,10,12,14,15,18,23,27,30,31,36,38,42`. The counted tapes must produce the reference value at those positions, but any other outputs may change. Exhaustive prefix replay gives exactly two tapes; they are the original and its 78-to-82 move since both already survive all 43 reads. The span 292 is therefore a consequence, not an input.

For the lower bound, each nonreference tape yields a mismatch support, the set of row positions where it differs from the target. Any bank forcing the two reference tapes must meet every such nonempty support. The certificate uses 31 supports: the three compulsory singleton reads plus 28 other sets. For each set E, the replay finds a nonreference tape whose nonempty mismatch support lies inside E. Hitting E is therefore necessary even if that witness mismatches fewer positions than E lists. None of the sets can be missed by a successful bank. The independent cardinality check branches on the elements of a shortest unhit set, exhausting 56,118 calls before ruling out budget 14. This converts the [one- and two-erasure census](https://github.com/eliottcassidy2000/math/blob/20fb42015055a5a27c7997fc381d585fb213eea5/research/weil-gilbreath-cap-ten-frontier-one-two-erasure-census.md) to a nonlocal optimality proof.

Archive comparisons: the [rooted tournament deletion register](https://github.com/eliottcassidy2000/abstract-structures/blob/369bf2c0a995289433fe655fd7a2532b531b2627/abstract-concepts/ordered-tournament-deletion-parity-and-scalar-extension-star.md) loses a global bit depending on the read family; here each missed support is a concrete lost distinction. The [divisor shore fixed-column read](https://github.com/eliottcassidy2000/abstract-structures/blob/122e10bb36cdb917510f82f7265e4d7c133560d2/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) distinguishes inclusions by separating pairs; here each read separates a tape from the full reference fiber instead of reconstructing a divisor order. The [cap-six hot-island census](https://github.com/eliottcassidy2000/math/blob/5c996c029837b289e975eec67ffa45e2b7c58a8a/research/weil-gilbreath-cap-six-exact-hot-cell-islands.md) uses a smaller gap alphabet to classify actual hot cells; no such exhaustion of actual prime tapes is assumed in the present conditional inverse result.

```js
const pos=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], B=[2,3,7,10,12,14,15,18,23,27,30,31,36,38,42];
const E=[[3],[10],[42],[1,2],[8,12],[12,16],[14,18],[15,19],[16,18],[4,7,9],[7,8,9],[27,28,30],[31,37,39],[31,37,41],[34,36,37],[38,39,41],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[21,22,23,33,34,40],[14,21,22,33,35,36,37],[18,21,22,25,26,38,39],[21,22,23,33,35,36,37],[24,26,27,28,29,33,34,40],[6,16,20,24,25,26,27,29],[25,26,27,28,33,35,40,41],[4,6,11,13,14,16,22,24,25,29],[4,6,11,13,14,17,19,20,25,26,27,28],[4,6,11,13,14,17,20,21,22,24,30,34],[6,8,11,13,14,15,16,17,25,26,27,28]];
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const W=D(D(D(D(pos).map(x=>x/2))));
function walk(allowed){
 let n=0, bad=0;
 function dfs(g,x,r,s,t,mismatch){
  if(g.length===46){n++;bad+=+mismatch;return;}
  for(let a=1;a<=5;a++){
   const i=g.length-3;
   const diff=i>=0&&D(D(D([...g.slice(-3),a])))[0]!==W[i];
   if(diff&&!allowed.has(i))continue;
   const y=x+2*a,R=r|1<<(y%3),S=s|1<<(y%5),T=t|1<<(y%7);
   if(R===7||S===31||T===127)continue;
   g.push(a);dfs(g,y,R,S,T,mismatch||diff);g.pop();
  }
 }
 dfs([],0,1,1,1,false);return {n,bad};
}
let calls=0;
function cover(F,b){
 calls++;
 if(!F.length)return true;
 if(!b)return false;
 const e=F.reduce((a,x)=>x.length<a.length?x:a);
 return e.some(x=>cover(F.filter(f=>!f.includes(x)),b-1));
}
if(E.some(e=>walk(new Set(e)).bad===0))throw Error("missing witness");
if(cover(E,14)||calls!==56118)throw Error("lower bound");
const upper=walk(new Set(W.flatMap((_,i)=>B.includes(i)?[]:[i])));
if(upper.n!==2||upper.bad)throw Error("upper bound");
```
