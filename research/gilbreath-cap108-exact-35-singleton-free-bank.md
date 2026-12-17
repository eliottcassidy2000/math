# The exact cap-108 budget of 35 is attainable without singletons

The [35-guard optimum](https://github.com/eliottcassidy2000/math/blob/59a3fee98be55e34b0fd0f33e37b2920d2693c09/research/gilbreath-cap108-ten-site-exact-35-crt-guards.md) was attained with prime 277 as a private singleton at half-slot 130. The unused prime **71** hits 130 and 201 in the same admissible residue 59. Replacing (277,130) by (71,59) leaves all 115 composite sites covered, preserves all ten prime marks, and gives every guard at least two physical hits. The largest used prime falls from 277 to **223**.

The top prime cannot be lowered by changing just its own row in this new bank. Without (223,39), exactly sites {39,262} are uncovered. Their difference is 223, so any prime covering both is necessarily 223. This is a statement about that frozen remainder, not a lower bound on the largest prime of every optimum. It illustrates the [named overlap principle](https://github.com/eliottcassidy2000/math/blob/8132485654735bdc07cf71283e31a8408292ca11/research/gilbreath-two-hit-primes-matching-reduction-and-residue-cycle.md): one leftover slot can use any available legal color, but two can force a unique color by their difference.

```js
const W=[0,12,24,60,102,151,205,259,265,271];
const U=Array.from({length:272},(_,i)=>i).filter(x=>!W.includes(x)&&x%3!==2&&x%5!==3&&x%7!==1);
const B=[[11,10],[13,1],[17,13],[19,17],[23,19],[29,13],[31,15],[37,17],[41,31],[43,27],[47,4],[53,8],[59,37],[61,6],[67,2],[73,25],[79,18],[83,11],[89,32],[97,84],[101,34],[103,23],[107,52],[109,75],[113,11],[127,45],[131,16],[139,117],[149,82],[151,9],[157,90],[167,7],[191,49],[223,39],[71,59]];
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;};
if(B.length!==35||new Set(B.map(x=>x[0])).size!==35||Math.max(...B.map(x=>x[0]))!==223||
 B.some(([p,h])=>!prime(p)||W.some(x=>x%p===h)||U.filter(x=>x%p===h).length<2)||
 U.some(x=>!B.some(([p,h])=>x%p===h)))throw Error("cover");
if(String(U.filter(x=>x%71===59))!=="130,201"||
 String(U.filter(x=>!B.some(([p,h])=>p!==223&&x%p===h)))!=="39,262")throw Error("marks");
```

CRT compatibility and the 34-guard exclusion are unchanged. No claim of a consecutive-prime occurrence is made.
