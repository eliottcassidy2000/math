# The 37 prime-skip aperture: Euler's 163 rail and a minimal trial-prime wheel

In the [37 fixture](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md), a state (q,a) admits the next step (q+2b,b), b=a±1>0, with a prime test on the new label. Its all-up rail is a²+a+17. The two downward moves 37→43→47 instead reach amplitude 2; from there always increasing gives **q=a²+a+41**, with discriminant −163. The second rail is precisely Euler's polynomial, not a numerical echo. The congruence (2a+1)²=−163 mod p has no solutions at any odd prime p≤37 (finite residue check below). Thus even the whole wheel through 37 allows an infinite path from this fixture. At a=40 the rail reaches 1681=41², exactly at move 40. This explains why testing primes ≤37 cannot recover the finite 43-move cutoff, rather than just recording a surviving far endpoint.

At depth 44 the upper bound for any label is 37+44(8+45)=2369, so trial primes through 47 test all labels there, and all labels are odd. Among subsets of those odd trial primes, the exact minimum number of guards needed to empty depth 44 is **eight**. Exactly four eight-guard banks work, with live-state totals across depths 0 to 43:
- 3,5,7,11,13,23,31,41: 145
- 3,5,7,11,13,23,31,43: 147
- 3,5,7,13,17,23,31,43: 173
- 3,5,7,11,23,31,41,47: 247

A guard p rejects multiples of p except p itself. States with identical (q,a) at one depth are merged. The genuine 43-move path survives every bank. This is a statement about the two marked moves in a skipped-prime family, not a cutoff for consecutive primes or for all skip histories. A bank may keep some composites, and minimality is over the trial primes ≤47, not arbitrary modular filters.

```js
const W=[3,5,7,11,13,17,19,23,29,31,37,41];
function census(W){
 let B=[[37,4]], sizes=[1];
 while(B.length && sizes.length<=44) {
  let C=new Map();
  for(const [q,a] of B) for(const s of [-1,1]) {
   const b=a+s, r=q+2*b;
   if(b>0 && W.every(p=>r===p||r%p!==0)) C.set([r,b].join(),[r,b]);
  }
  B=[...C.values()]; sizes.push(B.length);
 }
 return {B,sizes,total:sizes.reduce((a,b)=>a+b,0)};
}
const t=census(W);
if(t.total!==120||t.sizes.length!==45||t.sizes[44]) throw Error(JSON.stringify(t));
for(const p of W.slice(0,-1))for(let a=0;a<p;a++)
 if((a*a+a+41)%p===0)throw Error([p,a]);
const U=[...W,43,47];
const core=U.filter(p=>census(U.filter(q=>q!==p)).B.length);
if(String(core)!=="3,7,23,31") throw Error(core);
let opt=[],k=U.length;
for(let m=0;m<1<<U.length;m++){
 const w=U.filter((_,i)=>m>>i&1);
 if(w.length>k||core.some(p=>!w.includes(p)))continue;
 const s=census(w);
 if(s.B.length)continue;
 if(w.length<k){k=w.length;opt=[]}
 opt.push([w,s.total]);
}
if(k!==8||String(opt.map(x=>x[1]))!=="145,147,173,247")throw Error(JSON.stringify(opt));
```
