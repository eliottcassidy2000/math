# Cap-three, one wrong physical read: the adaptive optimum at ranks 2–5

This closes the one-read gap for small ranks in [Shannon's optimal physical bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md). Keep the empty complemented label and all labels of size at least two. Exact no-reread worst-case query counts at ranks 2,3,4,5 are respectively 3,6,7,9. In particular the lower bound 2h−1 is not universally attained: rank three needs the full 2h. The true zero tape is still accepted without separately identifying it.

The finite proof is an exhaustive decision-tree recurrence. A is the set of labels consistent with zero lies, B with one; M is the set of unused queries. The two successor branches for question S are formed by filtering A and B on the reported reply and moving labels from A to B if the report disagrees with them. Once the union contains at most one label a leaf works. The optional pruning inequality counts possible length-t transcripts: a label in A contributes t+1 distinct transcripts (each position can be its unique lie), while a label in B contributes one. A strategy may be padded to length t whenever there are at least t physical queries left, as there are at every state reached from these initial calls. Query 0 is constant one on all retained labels and can be dropped: the truthful branch gives no information, and following just that branch is at least as efficient. Every other physical query appears in M and is removed after one read. The recurrence is necessary and sufficient by induction on t.

Replay with plain JavaScript. The h=3 negative and h=4,5 positive cases decide exact optima using the generic 2h−1 to 2h bounds. This is not a general rank formula.

```js
const pop = (x) => {
  let n = 0;
  while (x) { x &= x-1; n++; }
  return n;
};
function feasible(h,t) {
  const N=1<<h;
  const C=Array.from({length:N},(_,i)=>i).filter(i=>pop(i)!==1);
  const Q=Array.from({length:N-1},(_,i)=>i+1);
  const yes=Q.map(q=>C.reduce((a,c,i)=>((q&c)===q)?a|(1<<i):a,0));
  const u=(1<<C.length)-1;
  const memo=new Map();
  function win(a,b,m,k) {
    const z=a|b;
    if ((z&(z-1))===0) return true;
    if (k===0 || pop(a)*(k+1)+pop(b)>2**k) return false;
    const key=[a,b,m,k].join();
    if (memo.has(key)) return memo.get(key);
    for (let i=0;i<Q.length;i++) if ((m>>>i)&1) {
      const x=yes[i], y=u^x, mm=m^(1<<i);
      if (win(a&x,(b&x)|(a&y),mm,k-1) &&
          win(a&y,(b&y)|(a&x),mm,k-1)) {
        memo.set(key,true); return true;
      }
    }
    memo.set(key,false); return false;
  }
  return win(u,0,(2**Q.length-1)|0,t);
}
for (let h=2;h<=5;h++) {
  const verdict=feasible(h,2*h-1);
  if (verdict!==(h!==3)) throw Error("rank "+h);
  if (h===3 && !feasible(h,2*h)) throw Error("rank 3 upper bound");
}
```
