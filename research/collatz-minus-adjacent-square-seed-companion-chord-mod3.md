# A mod-three third-mark veto on the entire signed 24-step adjacent bank

The [minus-rail square-pair lift](collatz-minus-adjacent-bank-all-dyadic-square-pair-pell-lifts.md) can make both the seed n and its fixed companion m square on each marked class. That pair of squares can **never** also have a raw square chord n+y at any of the 4,750,640 earliest affine-identical meetings in the [24-step adjacent bank](collatz-signed-adjacent-24-mod81-and-square-asymmetry.md). In fact the veto applies to **every fresh meeting on the minus rail**, with no time horizon and no requirement of synchronized starts. It does not concern later common vertices reached after the marked meeting.

On the minus rail n=2^ℓu+1, m=2^(ℓ−1)u+1. If both are square, 3|u (one otherwise has residue 2). Thus n≡1 mod 3. At the main post-run comparison address 3q+1 we also have 1 mod 3, where q=3^(ℓ−1)u. Every minus odd shortcut resets the residue to 1 mod 3, and each subsequent even shortcut toggles 1 and 2. Consequently n+y can be square only if the main word ends with an **odd** number of consecutive even steps, counting from the comparison address if it never takes an odd step. In that case the chord is divisible by 3; this is necessary, not sufficient.

At a fresh meeting of positive-time paths, the immediate predecessors are distinct. There is at most one predecessor of each parity, so one incoming step is odd. On the minus rail its landing is always 1 mod 3. Hence n+y≡2 mod 3, proving the veto at once, even asynchronously. If a competing path starts at the meeting, the square companion itself is 1 mod 3 as well, giving the same veto. The 24-step replay below illustrates this theorem as a check on the marked bank. The proof separates three issues: the pair of squares forces a ternary address; the comparison history supplies the last even-run parity; the raw chord combines them on that same address.

```js
const s=(()=>{

const H=24,stats=Array.from({length:H+1},()=>[0,0]), flags=new Set();
for(let q=1;q<2**H;q+=2){
 let a=3*q+1,b=q+1,A=3,B=1,z=0;
 for(let i=1;i<=H;i++){
  if(a%2){a=(3*a-1)/2;A*=3;z=0;}else{a/=2;z++;}
  if(b%2){b=(3*b-1)/2;B*=3;}else b/=2;
  if(a===b&&A===B){stats[i][z%2]++;break;}
 }
}
return stats;
})();
if(s.some(row=>row[1])||s.reduce((n,row)=>n+row[0],0)!==4750640)throw Error(s);
```
