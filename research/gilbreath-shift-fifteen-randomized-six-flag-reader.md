# Randomized reading in the six-flag shift-15 bank

In the [optimal 562-reserve bank](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md), there is a difference between maximum depth and maximum **expected** depth. The six named physical flags are 3, 5, 11, 173, 179, 181, in that order. With the report fixed before the reader's private random choices, the exact zero-error minimax expected cost is **16/3**. The deterministic worst case remains six. For a uniform full six-bit report, the optimal deterministic expected cost is **69/16**; fixing the output rule to the canonical centered-ball test instead costs **77/16** in that distribution.

This compares reader policies on the same bank, not storage across different banks. The adversary may select any actual four-loss set and up to two false flags independently of the reader's random seed. The randomized upper bound does not claim to apply to an adversary that changes the report after seeing that seed.

## Reduction

The dangerous world projections, least-significant bit first, are:
- class 1: 7 and 2;
- class 2: 57;
- class 3: 1, 7, 57 and 2;
- class 4: 1, 7 and 57.

These are the supports at sites 46,161,64,37 of the pinned depth-six profile; all other failure supports exceed four. A full report permits a class iff all of its listed projections are farther than two. There is no multiplicity shortcut: each guard at site 64 can be read once, even though they are interchangeable before the first read.

The lower bound uses six physical reports 9,17,27,33,43,51 with equal weights. Each is admissible: each is within two flips of at least one listed projection. For each partial transcript, intersect the legal output masks of **all 64** compatible completions, including completions assigned zero probability by the lower-bound distribution. If nonempty, stop; if empty, pay the total probability weight of that transcript and minimize the sum of the two child costs over unused coordinates. This exact integer recursion gives cost 32 for the six unit weights. Every deterministic zero-error tree has that lower bound, so a mixture also does.

The upper certificate takes the five trees below with integer weights 4,14,11,3,4 out of 36, then privately permutes the three guard names uniformly. A table entry [m,z,j] means: if the read mask is m and the observed ones are z, read coordinate j (zero-based). On a terminal choose any class in the intersection. The integer checker verifies every terminal and the upper bound for each report. No optimizer is needed to replay it.

Archive inputs: [matchable buffers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/locked-components-and-matchable-buffers.md) distinguish legal local moves from aggregate exposure; [mixed-radix probe failures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/mixed-radix-tilt-subgroups-and-correlated-probe-failure.md) distinguish interchangeable stages from lost choices; [composite-padding moment ranks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/composite-padding-exact-moment-ranks-through-4095.md) motivate a sparse adversary support instead of the uniform distribution.

```js
const trees=[[[0,0,3],[8,0,0],[8,8,0],[9,0,4],[9,1,4],[9,8,4],[9,9,4],[25,1,1],[25,8,5],[25,9,1],[25,16,5],[25,17,1],[25,24,1],[25,25,2],[27,1,2],[27,9,2],[27,11,5],[27,17,2],[27,19,5],[27,26,2],[29,29,1],[31,1,5],[31,13,5],[31,21,5],[31,26,5],[31,31,5],[57,40,1],[57,48,1],[59,43,2],[59,51,2]],[[0,0,1],[2,0,2],[2,2,0],[3,2,3],[3,3,2],[6,0,0],[6,4,3],[7,0,3],[7,1,3],[7,3,3],[7,7,3],[11,10,4],[14,4,4],[14,12,4],[15,0,4],[15,1,4],[15,3,4],[15,8,4],[15,11,4],[15,15,4],[27,26,5],[30,12,5],[30,20,5],[31,1,5],[31,8,5],[31,11,5],[31,16,5],[31,19,5],[31,31,5]],[[0,0,3],[8,0,4],[8,8,4],[24,0,5],[24,8,1],[24,16,1],[24,24,2],[26,8,0],[26,10,2],[26,16,0],[26,18,2],[27,8,5],[27,9,2],[27,16,5],[27,17,2],[28,24,0],[28,28,5],[29,24,1],[30,10,0],[30,18,0],[31,11,5],[31,13,5],[31,19,5],[31,21,5],[31,26,5],[56,32,0],[57,33,1],[59,33,2],[60,28,1]],[[0,0,3],[8,0,4],[8,8,0],[9,8,4],[9,9,2],[13,9,4],[13,13,1],[15,13,4],[15,15,4],[24,0,5],[24,16,0],[25,8,1],[25,16,1],[25,17,2],[25,24,5],[27,8,5],[27,16,5],[29,9,5],[29,17,5],[29,21,1],[31,13,5],[31,21,5],[31,31,5],[56,32,0],[57,24,1],[57,33,1],[59,33,2],[61,9,1],[61,17,1]],[[0,0,3],[8,0,4],[8,8,4],[24,0,1],[24,8,5],[24,16,5],[24,24,2],[26,0,2],[28,24,0],[28,28,5],[29,24,5],[30,0,0],[31,1,5],[56,8,1],[56,16,1],[56,40,2],[56,48,2],[58,8,2],[58,16,2],[60,28,1],[60,40,0],[60,44,1],[60,48,0],[60,52,1],[61,24,1],[61,40,1],[61,48,1],[62,8,0],[62,16,0]]];
const W=[[7,2],[57],[1,7,57,2],[1,7,57]], pop=m=>m.toString(2).replaceAll('0','').length;
const U=Array.from({length:64},(_,y)=>W.reduce((a,S,i)=>a|(+S.every(z=>pop(y^z)>2)<<i),0));
const allowed=(U,m,z)=>U.reduce((a,b,y)=>(y&m)===z?a&b:a,15);
function opt(U,h) {
 const M=new Map();
 function f(m,z){
  const k=64*m+z;
  if(M.has(k))return M.get(k);
  if(allowed(U,m,z))return 0;
  const r=h.reduce((a,b,y)=>a+((y&m)===z?b:0),0)+Math.min(...Array.from({length:6},(_,j)=>j).filter(j=>!(m>>j&1)).map(j=>f(m|1<<j,z)+f(m|1<<j,z|1<<j)));
  M.set(k,r);return r;
 }return f(0,0);
}
const D=[9,17,27,33,43,51];
if(D.some(y=>W.flat().every(z=>pop(y^z)>2)))throw Error('nonphysical lower input');
if(opt(U,U.map((_,y)=>+D.includes(y)))!==32 || opt(U,U.map(()=>1))!==276 ||
   opt(U.map((_,y)=>pop(57^y)<=2?1:2),U.map(()=>1))!==308)throw Error('lower/mean');
const weights=[4,14,11,3,4], tables=trees.map(T=>new Map(T.map(([m,z,j])=>[64*m+z,j])));
const Cs=tables.map(T=>U.map((_,y)=>{
 let m=0,k=0;
 while(T.has(64*m+(m&y))){const j=T.get(64*m+(m&y));if(m>>j&1)throw Error('repeat');m|=1<<j;k++;}
 if(!allowed(U,m,m&y))throw Error('unsafe');return k;
}));
for(let y=0;y<64;y++){
 const O=U.flatMap((_,z)=>((y^z)&7)===0 && pop(y>>3)===pop(z>>3)?[z]:[]);
 const s=weights.reduce((a,w,i)=>a+w*O.reduce((b,z)=>b+Cs[i][z],0),0);
 if(s>192*O.length)throw Error('upper');
}
```
