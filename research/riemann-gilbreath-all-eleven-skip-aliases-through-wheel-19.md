# All eleven four-gap prime skips survive the wheel through 19

Strengthen [Neményi's mod-210 example](https://github.com/eliottcassidy2000/math/blob/6c3f1cfb642008edd788c24376fcad1c01366d86/research/nemenyi-gilbreath-four-gap-all-masks-hide-one-skip.md). In the half-gap chart `h_j=3+(j mod 2)+2u_j`, every one of the eleven feasible masks has both a genuinely consecutive window and a window missing exactly one prime at the same start phase modulo **9,699,690 = 19#**. This preserves every wheel flag through 19, not just the difference triangle.

|Mask|Consecutive start|One-skip start|Omitted prime|
|---:|---:|---:|---:|
|3|2258251|21657631|21657637|
|4|21785657|2386277|2386289|
|5|3861223|13560913|13560947|
|6|132661|9832351|9832373|
|8|4364777|14064467|14064469|
|9|11874283|2174593|2174609|
|10|8269273|27668653|27668687|
|11|19618189|29317879|29317903|
|12|12177023|31576403|31576411|
|13|34708021|15308641|15308663|
|14|4899073|24298453|24298489|

The search enumerated all start primes in increasing order and retained the first window of both kinds per mask and phase. At this fixed modulus the least possible maximum of the 22 start positions is **34,708,021**, attained when mask 13 completes. These are finite witnesses to lost adjacency; they do not imply failure at every fixed wheel or at the prime-2 wall.

The witness table is independently reproducible by trial division, no probabilistic prime check or analytic input:
```js
const M=9699690, W=[[3,[2258251,21657631,6]],[4,[21785657,2386277,12]],[5,[3861223,13560913,34]],[6,[132661,9832351,22]],[8,[4364777,14064467,2]],[9,[11874283,2174593,16]],[10,[8269273,27668653,34]],[11,[19618189,29317879,24]],[12,[12177023,31576403,8]],[13,[34708021,15308641,22]],[14,[4899073,24298453,36]]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function offsets(mask){const o=[0];for(let j=0;j<4;j++)o.push(o[j]+2*(3+(j&1)+2*(mask>>j&1)));return o;}
for(const [m,[a,b,d]] of W){
 const o=offsets(m), trueOffsets=n=>Array.from({length:o.at(-1)+1},(_,i)=>i).filter(i=>prime(n+i));
 if(a%M!==b%M || String(trueOffsets(a))!==String(o) ||
   String(trueOffsets(b))!==String([...o,d].sort((x,y)=>x-y)))throw Error(m);
}
```
