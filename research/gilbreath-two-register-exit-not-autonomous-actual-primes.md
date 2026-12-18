# The two-register handoff is not an autonomous exit state

[Hardy’s 21 actual-prime receipts](https://github.com/eliottcassidy2000/math/blob/5a1dd82248641590d03cfe46eac4f2a4b3884c95/research/hardy-gilbreath-two-register-handoff-21-prime-receipts.md) need the incoming maximum and last depth attaining it to check their schedule. That need not be enough to regenerate the same two registers from one append. Here is a short actual-prime counterexample to a universal recurrence on those registers, with several additional marks held fixed.

The five-prime windows 521,523,541,547,557 and 2027,2029,2039,2053,2063 append the actual next primes 563 and 2069, respectively. Their original half-gap words are (1,9,3,5) and (1,5,7,5), both with span 36, first and last half-gaps (1,5), and next half-gap 3. The original right-edge vectors, from the raw row to the apex, are
```
(5,2,4,2) and (5,2,0,2).
```
Thus the maximum/last-depth pair is (5,0) in both; the entire ordered parity row is 1000, and the apex is 2. The common append sends the two right edges to
```
(3,2,0,4,2) and (3,2,0,0,2).
```
Even the new apex is equal, but the next pair is (4,3) versus (3,0). The effect is not caused by a different gap, apex, or parity tape. With those endpoint and span controls, width four is minimal: for at most three gaps the two endpoints and sum already recover the entire top word.

A useful partial closure rule: if the appended half-gap t is **strictly larger** than the old maximum M, then the new maximum is t and its last depth is the length of the initial zero run of the old right edge. Indeed while the previous value equals t, a zero leaves it at t and the first positive old value sends it strictly below t; from then on both operands are below t, so the difference cannot return to t. For a positive last raw half-gap the zero run is empty, so the new pair is simply (t,0) in the large-gap regime. At smaller appends the example shows that the intermediate edge heights can matter. This does not contradict finite sufficiency with an opposite-side input on the 21 particular receipts, nor check those joins separately.

```js
const P=[[521,523,541,547,557,563],[2027,2029,2039,2053,2063,2069]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function edge(v){const h=[];while(v.length){h.push(v.at(-1));v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}return h;}
for(const p of P){
 const q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))q.push(n);
 if(p.join()!==q.join())throw Error("not consecutive");
}
const H=P.map(p=>p.slice(1).map((x,i)=>(x-p[i])/2));
const old=H.map(x=>edge(x.slice(0,-1))), now=H.map(edge);
if(old.map(x=>x.join()).join("|")!=="5,2,4,2|5,2,0,2"||now.map(x=>x.join()).join("|")!=="3,2,0,4,2|3,2,0,0,2")throw Error("edge");
```

## The strict large-gap threshold is sharp, even with every last crossing known

Verified consecutive-prime packets (32443,32467,32479,32491,32497,32503) and (263023,263047,263063,263071,263077,263083) have old half-gap words (12,6,6,3) and (12,8,4,3). Both have span 54, endpoint half-gaps (12,3), and actual next half-gap 3, **equal** to the old maximum. Their old right edges are (3,3,3,3) and (3,1,3,3). Both parity tapes are 1111 and the last depth at or above each of heights 1,2,3 is 3, with no larger heights. The common append produces edges (3,0,3,0,3) and (3,0,1,2,1), so the next maxima are both 3 but the last maximum is at depth **4 versus 0**. Thus even the entire last-crossing record cannot extend the universal rule from t>M to t=M. This supplements the [six-gap counterexample where the next maximum itself differs](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md), rather than changing the 21-receipt verification.
