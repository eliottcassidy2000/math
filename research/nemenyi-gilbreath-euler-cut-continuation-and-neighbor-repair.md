# An Euler cut can be cool first and take much longer to recover

The adjacent [actual full Euler windows](littlewood-gilbreath-full-euler-cyclic-cut-hot-apex.md) starting at 441,104,233 and 441,104,249 have integer half-gap apices 0 and 12, respectively, at 39 half-gaps. Their continuation reverses that comparison. I extended both starts to 512 half-gaps by trial division and checked the [second actual hot full Euler window](erdos-gilbreath-full-euler-prime-windows-can-stay-hot.md) as a control.

| First prime | Apex at length 39 | First later binary apex | Last hot apex in the replay | Hot prefix count, lengths 39–512 |
|---:|---:|---:|---:|---:|
| 441,104,233 | 0 | length 60 | length 59, apex 2 | 20 |
| 441,104,249 | 12 | length 40 | length 43, apex 2 | 3 |
| 517,732,129 | 2 | length 40 | length 39, apex 2 | 1 |

Here "binary apex" means the one terminal entry is 0 or 1, not that a whole earlier row was binary. The first start has hot apex on every prefix of lengths 40 through 59. The second only at lengths 39, 41 and 43. Claims about last hot lengths are only through the specified replay.

## Exact neighbor repair

If \(A_\ell\) is the length-\(\ell\) apex on a fixed left start and \(B_\ell\) is the length-\(\ell\) apex one gap to its right, the last join gives
\[
 A_{\ell+1}=|A_\ell-B_\ell|.
\]
In particular on any interval where \(B_\ell\in\{0,1\}\), the integer excess \((A_\ell-1)_+\) drops by exactly one for each right-neighbor 1 until it reaches zero, and remains zero throughout the interval thereafter. A right-neighbor 0 does nothing. Hence a binary companion needs enough actual ones, not just binary values, to certify repair of a hot apex. In the matched cut, \(B_\ell\) is binary on lengths 44 through 512. At length 44 the left apex is 6. The five ones of \(B\) from lengths 44 through 59 occur at 45, 47, 49, 51, 59; the left first returns to the binary range at 60. This repair happens without knowledge of a prior cyclic label.

The same scalar identity applies at the prime-2 boundary in half-gap units. The first half-gap there is \(1/2\); its column is always half-integral and the right companion starts at 3. With a binary right companion the excess above \(1/2\) drops by one for each 1 until it is zero. From depth zero, the left column is identically \(1/2\) **if and only if** the prime-3 companion apices are all binary. None of the finite odd-prime replays establishes that condition.

## All cuts of the 39-gap ring

In the auxiliary cyclic extension, the whole row at depth 38 is the apex from each possible cut (an entry at that depth uses at most 39 consecutive input gaps). Using the actual half-gap word of the first window, exactly eight of the 39 cuts are hot. Their zero-based cut indices and apices are
\[
 (1,12),(3,11),(5,12),(7,13),(9,17),(11,19),(13,19),(15,18).
\]
The ring as a whole first becomes binary at depth 68. Only the given two cuts are certified as actual consecutive-prime windows; arbitrary other rotations and continuation around the ring are synthetic. Compare the [archived circular two-batch cuts](https://github.com/eliottcassidy2000/math/blob/a8084eb22eced4d67635869ea7b7910f888c7e75/research/gilbreath_six_circular_runs_two_batch_semicircle.md), where cut marks likewise contain information not present in the cyclic total.

## Replay

~~~js
function prime(p){if(p<2)return false;if(!(p&1))return p===2;for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;}
function scan(p,N){let q=p,edge=[],v={},apices=[],hot=[];for(let l=1;l<=N;l++){let r=q+2;while(!prime(r))r+=2;let a=(r-q)/2;q=r;let next=[a];for(const b of edge){a=Math.abs(a-b);next.push(a);}edge=next;apices.push(a);if(l>=39&&a>1)hot.push([l,a,q]);}return {start:p,firstCold:apices.findIndex((v,j)=>j>=38&&v<=1)+1,apices:apices.slice(38,68),hot:hot.slice(0,14),lastHot:hot.at(-1),hotcount:hot.length};}
for(const p of [441104233,441104249,517732129])console.log(scan(p,512));
const first=[8,27,3,10,11,18,3,19,5,13,15,5,6,9,13,50,3,7,9,8,3,12,1,9,2,9,10,6,8,10,15,5,22,8,1,11,3,13,9];
let u=first,d=0;while(u.some(v=>v>1)){
 if(d===38) console.log(u.map((v,i)=>[i,v]).filter(([i,v])=>v>1));
 u=u.map((v,i)=>Math.abs(v-u[(i+1)%u.length]));d++;
}
console.log(d,u.join(""));
~~~
