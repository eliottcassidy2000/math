# Both losses: the shift-first frontier for the 113 cap-42 aliases

The [six-name dual-erasure optimum](https://github.com/eliottcassidy2000/math/blob/1991ac9d2094f9564476576726b1719ed5ca6738/research/gilbreath-cap42-global-robust-fingerprint-and-dual-erasure.md) fixes the number of prime names first. Reverse the order: fix the number of physical shifts, allow all prime labels through a ceiling, and survive loss of any **one shift and one prime name**. Here is the exact frontier:

| Shifts | Least ceiling | Shift sets attaining ceiling |
|---:|---:|---:|
| 2 | impossible even uncapped | 0 |
| 3 | 38821 | 1 |
| 4 | 593 | 1 |
| 5 | 173 | 3 |
| 6 | 73 | 2 |
| 7 | 53 | 1 |
| 8 | 43 | 1 |
| 9 | 41 | 9 |

Ceiling 41 remains optimal through 16 shifts. The unique three-shift menu at its threshold is {54,200,270}. An example at the 9-shift elbow is {0,42,54,80,120,194,200,228,270}. Thus allowing extra names lowers the ceiling from 47 for the minimum six-name banks to 41, and the full sixteen shifts do not lower it further.

## Exhaustive second-order statistic

For a given shift set Z and alias, erase each shift of Z in turn. After each erasure, compute the **second smallest** distinct distinguishing prime available on the remaining shifts, or infinity if there are fewer than two. Take the maximum over aliases and erasures. This is the exact least passing ceiling because enabling every prime below it is permitted, and any smaller ceiling leaves a one-prime deletion that destroys one pair's entire fingerprint. The order of the two losses makes no difference. No choice of a prime subbank is being optimized here.

Use A,H,S from the [proper-factor fingerprint replay](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md). Its factor list includes every useful prime. Run:
```js
const row=A.map(([a,b])=>[...new Set([...S.get(a).keys(),...S.get(b).keys()])]
 .sort((x,y)=>x-y)
 .map(p=>[p,(S.get(a).get(p)??0)^(S.get(b).get(p)??0)]).filter(([,m])=>m));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x&(x-1)]+1;
const ans=Array.from({length:17},()=>[Infinity,0,0]);
for(let z=1;z<65536;z++){
 const k=pc[z],lim=ans[k][0];let cap=0;
 for(let y=z;y&&cap<=lim;y&=y-1){
  const w=z^(y&-y);
  for(const D of row){
   let n=0,p2=Infinity;
   for(const [p,m] of D){if(p>lim)break;if((w&m)&&++n===2){p2=p;break;}}
   cap=Math.max(cap,p2);if(cap>lim)break;
  }
 }
 if(cap===Infinity||cap>lim)continue;
 if(cap<lim)ans[k]=[cap,0,z];
 ans[k][1]++;
}
const want=[[38821,1],[593,1],[173,3],[73,2],[53,1],[43,1],[41,9],[41,109],[41,360],[41,450],[41,267],[41,84],[41,14],[41,1]];
if(ans[2][0]!==Infinity||JSON.stringify(ans.slice(3).map(x=>x.slice(0,2)))!==JSON.stringify(want))throw Error('frontier');
const unpack=z=>H.filter((_,i)=>z>>i&1);
if(unpack(ans[3][2]).join()!=='54,200,270')throw Error('first menu');
```
This is finite identification under two kinds of lost probes, not primality certification.
