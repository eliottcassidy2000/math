# Small noisy reads for the 37 prime-skip aperture

On the exact 120-state [prime-skip example](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md), knowing terminal prime q does not fix the aperture amplitude a. The smallest universal extra modulus is 10 (16 if only powers of two are allowed). With one arbitrary wrong residue, four fixed reads at moduli no larger than 7 suffice. The only four-read banks at that precision are {3,4,5,7} and {4,5,6,7}; no bank using distinct moduli all ≤6 can correct one error, even with more reads. If depth is known, the 120-state replay already recovers the amplitude from q and depth alone.

## What the small moduli must separate

Replay the legal steps (q,a)→(q+2(a±1),a±1) with prime target and positive amplitude from (37,4). There are 98 different terminal prime labels, 19 with multiple histories. The amplitude differences between histories at a common q are exactly {1,3,4,5,6,7,8,9}. Therefore a single modulus works exactly when it divides none of these differences: this gives 10 and, on the binary ladder, 16.

To correct one wrong residue, the readings of any two amplitudes must differ in at least three coordinates. Every modulus ≤9 fails to distinguish some pair, so three such fixed reads cannot work. With all five moduli 2 through 6, the difference 6 is still seen at only two coordinates (4 and 5). Adding 7 makes the largest modulus sharp: for the two exhibited four-read banks no listed difference is divisible by two moduli in the same bank. For necessity of the amplitude, any two different amplitudes at the same q give different apices after a sufficiently large next prime: the appended half-gap h is then beyond both ends of the aperture, and the apices are 2(h−a)−5. This does not require the next prime to be consecutive with the original prefix. It is a finite skipped-prime model, not a leading-wall result.

The sharp binary modulus 16 here measures the missing aperture amplitude. It is different from reading 16 as an incoming square-sum vertex: the [older square-sum construction](https://github.com/eliottcassidy2000/math/blob/def3e9696a19482232d44317be6ef253cfa1a8e7/research/hardy-square-sum-25-marked-clock-node-to-edge-switch.md) turns that node into the named contact 9–16. Both examples ask which extra mark restores a lost distinction, rather than equating the two occurrences of 16.

## Exact replay

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
let B=[[37,4,0]],D=new Map();let count=0;
while(B.length){count+=B.length;for(const [q,a,r] of B){if(!D.has(q))D.set(q,[]);D.get(q).push([a,r]);}
B=B.flatMap(([q,a,r])=>[-1,1].filter(e=>a+e>0&&prime(q+2*(a+e))).map(e=>[q+2*(a+e),a+e,r+1]));}
const co=[...D.entries()].filter(([,S])=>S.length>1), diffs=[...new Set(co.flatMap(([,S])=>S.flatMap(([a],i)=>S.slice(i+1).map(([b])=>Math.abs(a-b)))))].sort((a,b)=>a-b);
const bank=(B,e)=>diffs.every(d=>B.filter(m=>d%m).length>=2*e+1);
function combos(M,k,start=2){if(!k)return [[]];let out=[];for(let i=start;i<=M-k+1;i++)for(const J of combos(M,k-1,i+1))out.push([i,...J]);return out;}
const mins=Array.from({length:10},(_,j)=>j+2).map(M=>[M,combos(M,4).filter(B=>bank(B,1))]);
if(count!==120||D.size!==98||co.length!==19||String(diffs)!=="1,3,4,5,6,7,8,9")throw Error("census");
if(co.some(([,s])=>new Set(s.map(([,r])=>r)).size!==s.length))throw Error("depth");
if([2,3,4,5,6,7,8,9].some(m=>bank([m],0))||!bank([10],0)||!bank([16],0))throw Error("one modulus");
if(bank([2,3,4,5,6],1)||JSON.stringify(mins[5][1])!==JSON.stringify([[3,4,5,7],[4,5,6,7]]))throw Error("bank");
```
