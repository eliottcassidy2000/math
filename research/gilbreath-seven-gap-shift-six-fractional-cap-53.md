# Seven-gap shift six: fractional cap 53 versus single-start cap 59

This extends the [six-gap fractional/integer comparison](https://github.com/eliottcassidy2000/math/blob/5b90bf4cab65381e73b5ee15f600f4e9116bae2d/research/gilbreath-six-gap-exact-fractional-versus-integer-crt-caps.md). In the fractional model each odd prime assigns total weight at most one among residue classes avoiding the endpoints; every interior half-offset must get weight at least one. As before, an odd start handles the opposite parity via divisor 2. The lower certificate purchases at most the largest weighted residue row from each prime bucket.

## Seventh gap: the integrality gap moves to shift 6

The [seven-gap extension](https://github.com/eliottcassidy2000/math/blob/49047eee1ffcc9d08ab2d11e5bba5d6997f4388b/research/ramanujan-gilbreath-seventh-gap-exact-maxima-shifts-3-6.md) proves the integer cap **59** at shift 6, and proves why shift 3 cannot extend (its next mark consumes the last allowed residue modulo 5). Shift 6's **fractional** cap is **53**, not 59. A 238-ticket bank below attains 53. At the preceding prime cap 47, column demand 45 exceeds the sum of row-price maxima 44. Thus shift 6 has no integrality gap at six gaps and does have one at seven. No claims about smallest ticket denominator are made.

The endpoint-admissibility check is separate: a cover restricted to composite cells does not make a full marked residue set admissible. Shift 3's extra endpoint is obstructed even if someone were to exhibit fractional coverage of its interior.

```js
function board(a,cap){const E=[0];for(const b of [0,2,7,8,0,18,0])E.push(E.at(-1)+a+b);
const X=Array.from({length:E.at(-1)},(_,i)=>i).filter(i=>!E.includes(i)),P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=cap);
const B=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>x%p!==r)).map(r=>[r,X.flatMap((x,i)=>x%p===r?[i]:[])]).filter(x=>x[1].length));return {E,X,P,B};}
const F=[[[1,238]],[[3,238]],[[2,131],[4,82],[3,25]],[[9,97],[2,107],[10,34]],[[11,33],[4,108],[10,95],[5,2]],[[11,37],[15,85],[5,116]],[[7,83],[12,52],[16,56],[17,47]],[[3,32],[5,108],[13,34],[20,56],[12,8]],[[15,95],[21,142],[16,1]],[[29,156],[4,27],[26,45],[13,10]],[[5,12],[17,58],[29,45],[35,39],[20,84]],[[20,1],[4,29],[9,12],[24,73],[39,14],[1,33],[15,14],[21,62]],[[11,86],[32,37],[29,37],[26,78]],[[45,5],[39,3],[42,5],[12,179],[36,2],[15,44]],[[35,1],[36,60],[39,23],[1,4],[42,92],[45,58]]];
const {E,X,P}=board(6,53), K=238;
if(F.length!==P.length || F.some((v,j)=>v.reduce((s,[r,k])=>s+k,0)!==K||
  v.some(([r,k])=>k<0||r<0||r>=P[j]||E.some(e=>e%P[j]===r))))throw Error("illegal");
if(X.some(x=>F.reduce((s,v,j)=>s+v.reduce((t,[r,k])=>t+(x%P[j]===r?k:0),0),0)<K))throw Error("uncovered");
const W=[0,1,0,0,1,0,0,0,0,1,1,0,1,0,1,0,0,2,1,0,0,1,0,2,0,2,1,0,2,0,0,2,2,0,0,2,0,2,0,2,2,0,0,0,2,1,0,0,2,0,1,1,0,1,1,0,1,0,0,1,1,0,0,1,0,1,0,1,1,0], L=board(6,47);
if(W.length!==L.X.length||W.some(w=>!Number.isInteger(w)||w<0)||
  W.reduce((s,w)=>s+w,0)!==45||
  L.B.reduce((s,b)=>s+Math.max(0,...b.map(([,I])=>I.reduce((t,i)=>t+W[i],0))),0)!==44)throw Error("dual");
```
