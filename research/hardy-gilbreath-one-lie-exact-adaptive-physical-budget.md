# Exact adaptive read count for the maximal one-lie Gilbreath impulse bank

Close the one-read gap in [Shannon's maximum one-lie physical bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md). For a dyadic horizon 2^h, retain the complemented impulse labels C=∅ and |C|≥2. Physical query S asks if S⊆C. There is at most one arbitrary wrong answer and no rereads. The exact worst-case adaptive count is 2h−1 for h=2 and h≥4, and 6 for h=3. The zero gate tape is accepted by every decoded impulse tail, so it imposes no identification requirement.

## General strategy

Read singleton queries until either they are exhausted or the third reported positive appears. With fewer than three positives at exhaustion, use Shannon's branches: no positive implies ∅; for one positive, the lie is spent and its h−1 pair queries locate a missing partner or show ∅; for two positives, test outsiders with one anchor, and confirm the first positive with the other anchor. These cost at most 2h−1.

If the third positive appears on query k, write A={a,b,c} for the positive sites. Query the triple A immediately, before exhausting the singleton bank.

* **Triple reports zero.** The lie is already spent, either at the triple itself or at one of the singleton positives. There are just four possibilities for C∩A: A or any of its three two-subsets. Two pair queries {a,b} and {a,c} distinguish them. Every previously read outsider singleton was truthful, and each unread outsider needs only one singleton query. The cost is k+1+2+(h−k)=h+3≤2h−1 for h≥4.
* **Triple reports one.** All three anchors truly belong to C. Otherwise both a singleton positive and the triple would be lies. For every outsider, compare its singleton answer (using the previous answer if already read) with its pair answer using anchor a. At the first mismatch, if any, query its pair with anchor b to break the tie. There cannot be a second mismatch, so at most one tie-break read is charged. The total is at most k+1+(k−3)+2(h−k)+1=2h−1. The triple and both kinds of pair query are distinct from all prior sites and from each other.

The earlier adversarial 2h−1 lower bound still applies. For h=2 the fixed bank already has three tests and is optimal.

## The exceptional three-coordinate game

Five reads are impossible even allowing the triple query. The six-test fixed bank works. Here is an exhaustive decision-tree check of the lower bound. A is the set of hypotheses with the lie unspent; B consists of those that have already spent it. The answer bit preserves agreeing labels and transfers disagreeing A labels into B. Any successful strategy must make both branches succeed. The all-constant query S=∅ is useless: the adversary may always give its common truthful answer, so a strategy can merely simulate that response without reading.

```js
const labels=[0,3,5,6,7], all=(1<<labels.length)-1;
const yes=Array.from({length:8},(_,s)=>
  labels.reduce((z,c,i)=>z+(((c&s)===s)?1<<i:0),0));
const memo=new Map();
function win(a,b,q,d){
  const u=a|b;
  if((u&(u-1))===0)return true;
  if(!d)return false;
  const key=[a,b,q,d].join(',');
  if(memo.has(key))return memo.get(key);
  for(let s=1;s<8;s++)if(q&(1<<s)){
    const y=yes[s], n=all^y, r=q^(1<<s);
    if(win(a&y,(b&y)|(a&n),r,d-1) &&
       win(a&n,(b&n)|(a&y),r,d-1)){
      memo.set(key,true); return true;
    }
  }
  memo.set(key,false); return false;
}
if(win(all,0,254,5)||!win(all,0,254,6))throw Error('unexpected budget');
```

Thus the third positive is the right time to switch to a triple, not after every singleton has already been spent. This improves the adaptive query budget at fixed robustness, not the number of retained impulses or a theorem on prime gaps.
