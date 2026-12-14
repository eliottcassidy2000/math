# A fixed insurance layout needs at least 51 lanes if it retains the calibrated 35

The [old erasure census](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) gives 19 paid drivers after losing either lane 40 or 248, and just 3 after losing both. The existing [56-lane redesign and adaptive-repair bound](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) shows that one specified erasure needs at least eight extra lanes. Requiring **the same added set** to protect against either possible single erasure raises that lower bound to sixteen. This yields a **51–58 lane bracket** for fixed one-erasure insurance retaining the original 35-lane layout. The best arbitrary redesign is a different question.

## One common pivot basis for several erased-bit hypotheses

Start with a meet-closed read Q that covers all output coordinates. In each of its buckets choose one representative coordinate. The old measurement kernel has a star basis in each bucket: take the XOR of the representative and each other member. Suppose a common added read list has rank r on this kernel. Choose r star vectors whose images form a basis of the new equations. Denote by t_j how many chosen pivots belong to bucket j, so Σ t_j=r. This basis is chosen once and does **not** depend on the lost lane.

Fix any candidate old bucket parity word P compatible with the surviving old reads. Start with one at the representative in each odd bucket and zero everywhere else. All prescribed new raw lane values are attainable on this old affine fiber: the raw rows are independent even when the erased bits are fixed to hypothetical values. Correct the new equations using a subset of the r selected pivots. If l≤t_j vectors are used in bucket j, the other l coordinates become 1 and the representative toggles l times. Relative to the starting parity epsilon=0 or1, the weight increase is exactly
```
f_epsilon(l) = l + (1−2 epsilon)(l mod 2).
```
This function is nondecreasing in l. It is a tighter charge than counting every pair update as two: all the updates at one bucket share the same representative.

Now compare two erasure hypotheses whose odd buckets **cover every original bucket**. The chosen pivots are the same; their used subsets can differ. If the original parity bits in a bucket are opposite, f_0(t)+f_1(t)=2t. If they are both odd, the sum is at most 2t. Therefore there are two compatible completions, one for each loss, whose weights sum to at most the sum of their old minimum weights plus **2r**. In particular at least one failure leaves at most the average of the old minima plus r paid outputs.

More generally with h hypotheses and m_j of them odd in bucket j, the total additional weight of their compatible completions is at most Σ_j [h t_j + (h−2m_j)(t_j mod2)]. Thus if every bucket is odd in at least half the hypotheses, their *average* minimum increases by at most one per added lane. The argument does not require the enlarged query set to be meet-closed. It does require a common added set; when the loss is reported first and the choice of repairs changes accordingly, this particular simultaneous bound does not apply.

## Apply to 40 and 248

For loss of lane 40 choose the opposite value of that erased raw bit, leaving every other old value fixed; similarly for 248. Their inverse Pascal columns each flip 16 buckets, and those supports are disjoint (the double loss flips 32). Hence the two 19-paid minimum words have union all 35 buckets. A fixed extension with r new lanes has a possible single-loss outcome with at most 19+r paid drivers. To preserve 35 for every single loss, r≥16; the resulting minimum total read length is at least 51.

For an upper bound retaining Q, take the union of Q with the earlier verified 56-lane protected redesign. The latter lacked just old lanes 506 and 510. Their union has 58 lanes, and protection is monotone upon adding observations: losing an old or new lane cannot yield fewer than the 35 already guaranteed by the protected subset. Direct replay on that union gives undamaged floor 39 and worst single-erasure floor 35. This does not resolve the 51–58 gap, nor the global 37–56 bracket when the original layout need not be retained. As throughout, unread labels are arbitrary within the binary model; no all-depth wall conclusion follows.

## Replay of the two disjoint losses

```js
const p=[],S=new Uint8Array(110000);for(let x=2;p.length<8195;x++)if(!S[x]){
 p.push(x);for(let j=x*x;j<S.length;j+=x)S[j]=1;
}
const b=Array.from({length:512},(_,v)=>{let z=0;for(let j=0;j<16;j++)z^=((p[8192-512*j-v]-1)>>1)&1;return z});
const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511], R=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
function score(Q,e=-1){
 const a=[];for(let x of Q.slice().sort((a,b)=>a-b)){
  let y=b[x]^+(x===e);for(let z of a)if((x&z)===z)y^=1;
  if(y)a.push(x);
 }return a;
}
const X=score(Q,40),Y=score(Q,248),U=[...new Set(Q.concat(R))];
if(X.length!==19||Y.length!==19||new Set(X.concat(Y)).size!==35||
 U.length!==58||!U.every(x=>U.every(y=>U.includes(x&y)))||
 score(U).length!==39||Math.min(...U.map(e=>score(U,e).length))!==35)throw Error("insurance");
```
