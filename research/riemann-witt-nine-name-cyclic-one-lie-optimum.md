# Nine names: exact one-lie budget 18, using a cyclic design

Extend the [eight-name optimum](https://github.com/eliottcassidy2000/math/blob/1c7c32957ad53e74f98bb7313cc62fba6b1ecfb4/research/hardy-eight-mark-optimal-one-lie-quartet-bank.md) and [seven-name optimum](https://github.com/eliottcassidy2000/math/blob/6892a7fb7f09657753316cc5fe7e6f8fa685e7c4/research/riemann-witt-seven-mark-one-lie-quartet-optimum.md). The exact fixed budget for one arbitrary wrong signed quartet report on nine names is **18**. An isolated collision forces every pair into three quartets, requiring at least 36·3/6=18. The upper bank consists of the nine translates of each of the two 4-sets **{0,1,2,4} and {0,1,4,6}** on the cyclic group Z/9.

The unordered circular chord-count vectors at lengths 1,2,3,4 are (2,2,1,1) and (1,1,2,2). All pairs therefore occur three times. This verifies the necessary design property. Separately, the linear pair-contrast rows retain rank 27 after any two deletions, even over F₂ after gauging away the reference star. This suffices over Q (dimension 36−9=27), so it works for all local named depth trees, not just the isolated collision model. All 153 two-report deletions are checked in the replay.

The cyclic order is essential to this certificate, rather than just the common count of nine labels. Carry-free translation on F₃² gives 14 orbits of four-sets; exactly three two-orbit banks balance the pairs, and none passes the rank-27 replay over F₂. That exploratory result alone does not establish failure in the actual p-adic tree sector for those banks. The successful bank wraps one cyclic coordinate; it does not identify the two translation groups.

```js
const V=Array.from({length:9},(_,i)=>i);
const S=(a,k)=>k?a.flatMap((x,i)=>S(a.slice(i+1),k-1).map(t=>[x,...t])):[[]];
const E=S(V.slice(1),2);
const A=[[0,1,2,4],[0,1,4,6]].flatMap(P=>V.map(j=>P.map(x=>(x+j)%9).sort((a,b)=>a-b)));
if(new Set(A.map(q=>q.join(""))).size!==18)throw Error("repeated read");
for(const [a,b] of S(V,2))if(A.filter(q=>q.includes(a)&&q.includes(b)).length!==3)throw Error("pair count");
const f=(a,b)=>a===0?0:1<<E.findIndex(([i,j])=>a===i&&b===j);
const R=A.map(([a,b,c,d])=>[f(a,b)^f(c,d)^f(a,c)^f(b,d), f(a,b)^f(c,d)^f(a,d)^f(b,c)]);
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){
 const basis=[];let r=0;
 for(let h=0;h<18;h++)if(h!==i&&h!==j)for(let x of R[h])while(x){
  let t=31-Math.clz32(x);if(basis[t])x^=basis[t];else{basis[t]=x;r++;break;}
 }
 if(r!==27)throw Error([i,j,r]);
}
```
The lower bound is realized by split trees at p≥9. This is a fixed named local readout, not arithmetic gluing between primes.
