# An optimal 35-guard cap-108 bank uses no prime above 191

The [exact additional budget is 35](https://github.com/eliottcassidy2000/math/blob/59a3fee98be55e34b0fd0f33e37b2920d2693c09/research/gilbreath-cap108-ten-site-exact-35-crt-guards.md). The explicit bank below reaches it with largest prime **191**. It changes the promotion trace, rather than trying to replace the forced last pair in the [singleton-free bank with largest prime 223](https://github.com/eliottcassidy2000/math/blob/03a6101b9485b9b739b23c8b07cfed07a5292524/research/gilbreath-cap108-exact-35-singleton-free-bank.md). This is an upper bound on the minimax prime cutoff, not a claim that 191 is sharp. The new bank permits singleton guards.

After fixing the 16 promoted guards and 16 residual pairs, the only unassigned sites are 27, 142 and 144. The promotion/matching relaxation allowed arbitrary fresh singleton primes; checking the actual unused-prime incidence instead assigns them **103, 109 and 149**, at residues 27, 33 and 144 respectively. Thus there is no need to pay for a prime above the window to fill a deferred singleton. The three assigned primes are distinct and legal with respect to all ten marks. This is the [finite-bank Hall layer](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md), used to turn an initially relaxed solution into an actual small-prime certificate.

```js
const W=[0,12,24,60,102,151,205,259,265,271];
const U=Array.from({length:272},(_,i)=>i).filter(i=>!W.includes(i)&&i%3!==2&&i%5!==3&&i%7!==1);
const B=[[11,9],[13,4],[17,3],[19,2],[23,19],[29,20],[31,16],[37,2],[41,9],[43,29],[47,34],[53,8],[59,11],[61,6],[73,51],[83,7],[127,45],[107,5],[67,50],[79,8],[179,52],[151,66],[97,84],[101,94],[137,100],[131,79],[113,46],[71,55],[191,25],[167,10],[139,96],[89,56],[103,27],[109,33],[149,144]];
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>1;};
if(B.length!==35||new Set(B.map(x=>x[0])).size!==35||Math.max(...B.map(x=>x[0]))!==191||
 B.some(([p,h])=>!prime(p)||W.some(x=>x%p===h))||
 U.some(x=>!B.some(([p,h])=>x%p===h)))throw Error("cover");
if(String(U.filter(x=>!B.slice(0,32).some(([p,h])=>x%p===h)))!=="27,142,144"||
 String(U.filter(x=>!B.some(([p,h])=>p!==191&&x%p===h)))!=="25,216")throw Error("boundary");
```
In this bank the prime 191 alone covers the last pair {25,216} after deleting that row, hence cannot be changed in isolation. This says nothing about a coordinated repair. The result is for the modular cover and not for actual consecutive primes.
