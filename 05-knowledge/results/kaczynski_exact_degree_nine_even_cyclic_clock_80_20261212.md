# The exact first degree-nine even cyclic clock is 80

2026-12-12. [The Frobenius obstruction](https://github.com/eliottcassidy2000/math/commit/a0808b5714abd2e57e4b6f0816fb767dda73c7dd) rules out 74. The remaining even clocks 76 and 78 admit no nine-mark modular Sidon set, while 80 does. Thus 80 is the exact bank order for degree nine in this cyclic shift mechanism. This does not constrain noncirculant reflection charts at the same orders.

At either unresolved modulus, any nine-mark Sidon set uses 72 distinct directed nonzero differences. There are fewer than 72 nonunit residues, so some difference is a unit. Translate its tail to zero and multiply by the inverse of the difference, so the mark list starts with \(0,1\). The exact search then enumerates increasing extensions of this pair. Store an unsigned circular distance each time an unordered pair of marks is formed. A repeat or an appearance of the antipodal distance rejects that branch: these are precisely the ordered-difference collision tests. There are 339,471 and 427,227 visited nodes at 76 and 78 respectively; no complete branch.

At 80 the witness is
\[
 \{0,1,3,9,22,27,34,38,66\}.
\]
It already has difference 1, giving connectedness, and translating by 31 makes its sum \(-1\pmod{80}\). Thus [the programmable reflection rail](https://app.slack.com/archives/C0CR5PHT4LR/p1797037749805079) gives a connected saturated odd-hub chart on \(9\cdot80=720\) physical labels, with girth exactly six (three distinct shift types always supply a six-cycle). An independent bitmask search gives the same negative counts and same witness.

## Replay

```javascript
console.log((function(){

function independent(M,k){
 const A=[0,1],used=new Uint8Array(M/2+1);used[1]=used[M/2]=1;
 let nodes=0;
 function go(start){
  nodes++;
  if(A.length===k)return A.slice();
  for(let u=start;u<=M-(k-A.length);u++){
   let delta=[],ok=true;
   for(const v of A){
    const c=Math.min(u-v,M-u+v);
    if(used[c]){ok=false;break;}
    used[c]=1;delta.push(c);
   }
   let found;
   if(ok){A.push(u);found=go(u+1);A.pop();}
   for(const c of delta)used[c]=0;
   if(found)return found;
  }
  return null;
 }
 return [go(2),nodes];
}
return [76,78,80].map(M=>[M,independent(M,9)]);

})());
```
