# Adaptive fault certificates for the wider 248-gap guard

In the [minus-four guard model](https://github.com/eliottcassidy2000/math/blob/7371de9423b1c922e780a6c672f119a61ccab0ea/research/nemenyi_gilbreath_248_widened_guard_noisy_xor_vs_raw_counts.md), verify the actual safe row, rejecting every unsafe alternative (other safe rows need not be accepted). The exact adaptive prices are

| Observer | Clean | One visible erasure | One wrong answer |
|---|---:|---:|---:|
| XOR of switch bits | 2 | 3 | 4 |
| Raw contiguous height sum | 2 | 3 | 5 |

The fixed counterparts for one wrong answer were 5 and 6. This tests the stated one-step hot-drop model, not the exact cooling date or the larger mixed height envelope.

## The adaptive gains

In both models keeping +16 and +98 at their reference heights certifies the full guard. For one erasure read those two singleton bits/heights, retrying the one lost query. The clean lower bound in the linked work gives the three-read erasure lower bound: an adversary may erase the first query.

For one lie and raw sums, read both singleton heights twice. If both pairs agree, accept exactly when both agree with their reference heights. If a pair disagrees, the lie is spent; one further query resolves that pair. This certifies any row with the two actual marks and cannot accept an unsafe row. The 21-state restriction below rules out four queries even to distinguish the actual row alone from unsafe alternatives.

For one lie and XORs, encode the two actual-value checks as x,y,x+y with baseline 000. A reply of weight zero is necessarily the reference pair; a reply of weight at least two cannot come from it. If the reply has weight one, exactly two different nonzero message pairs also fit it with one lie. All three candidates have spent their lie, and a linear functional can take value one on both nonzero alternatives (they are independent) and zero on the reference pair. One additional read resolves the decision. For a lower bound, restrict to the plane spanned by the +98 flip and the simultaneous +16/+17 flip: all three nonzero states are unsafe. Whatever the first XOR, a nonzero unsafe state shares the reference's truthful reply. Two remaining queries cannot separate them against one lie, because their combined remaining lie allowances are two.

## Exact raw-sum lower bound

Use ordered flip sites +16,+17,+20,+21,+98 with signed raw changes −1,−1,+1,+1,−1 after dividing by four. Freeze all other marks. The 20 unsafe masks below are precisely those with both first two bits set or the last bit set on this restriction. This restricted truth table is obtained by applying the linked shared-input replay to these 32 masks; no monotonicity on the larger family is used. The adversary need only offer these unsafe states and the reference. Every possible raw contiguous interval restricts to a contiguous band of the five addresses. Replies not realized by a surviving exact state all have the same effect: every remaining state spends one lie. The recursion checks all bands and every response, including such replies.

~~~js
const V=[0,...Array.from({length:32},(_,i)=>i).filter(i=>(i&3)===3||(i&16))];
const s=[-1,-1,1,1,-1],Q=[];
for(let a=0;a<5;a++)for(let b=a;b<5;b++){
 const M=new Map;
 V.forEach((x,i)=>{
  let y=0;for(let k=a;k<=b;k++)y+=((x>>k)&1)*s[k];
  M.set(y,(M.get(y)??0)|(1<<i));
 });
 Q.push([...M.values(),0]);
}
const mem=new Map;
function ok(A,B,d){
 const S=A|B;
 if(!(S&1)||S===1)return true;
 if(!d)return false;
 if((A&1)&&(A&~1)&&d<=2)return false;
 if(d<=1&&((A&1)&&(B&~1)||(B&1)&&(A&~1)))return false;
 const k=[A,B,d].join();
 if(mem.has(k))return mem.get(k);
 for(const M of Q)
  if(M.every(m=>ok(A&m,(B&m)|(A&~m),d-1))){mem.set(k,true);return true;}
 mem.set(k,false);return false;
}
if(V.length!==21||ok((1<<V.length)-1,0,4))throw Error('raw lower bound');
~~~

## Any number of independent failure directions, one lie

Suppose k named binary bits agreeing with the reference certify safety, and a k-dimensional witness subspace has every nonreference state unsafe for the verification problem. Then the exact adaptive XOR price is k+2 against one lie, and k+1 against one erasure. This applies at k=3 to the [combined-envelope failure cube](https://github.com/eliottcassidy2000/math/blob/4f36720970f7f42e64c14fcc5892bd718a8d2d5e/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md#noisy-verification-of-the-actual-passing-report).

Ask the k bits and their total parity, giving the even-weight subspace of length k+1. If the answer has weight one at coordinate i, the only nonzero candidates still compatible are the k vectors e_i+e_j with j≠i. They form a basis of the even-weight subspace. All candidates, including the zero reference, have spent one lie, so one further linear read taking value one on that basis decides. The other answer weights decide immediately. Conversely, after k−1 truthful reference replies, a nonzero unsafe direction in the witness subspace still matches those replies. Two remaining queries cannot separate those two possible worlds with one lie left on each. Erasure is the usual parity retry (and erasing the first query gives the lower bound).
