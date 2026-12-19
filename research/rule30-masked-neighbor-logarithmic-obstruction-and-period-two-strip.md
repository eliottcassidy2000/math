# The Rule 30 masked-neighbor deadline is compatible with only logarithmically many marks

For the public Rule 30 impulse, an eventual period p in the center forces its retained right-neighbor mask m to disagree with every p-divisible shift h in [a,2a+h−1] for all sufficiently late starts a, by the [left-rim inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md). A recent [prefix-isometry refinement](https://github.com/eliottcassidy2000/math/blob/08ee8deeae510545b6eaecbd68e0dbacc675d349/research/rule30-masked-neighbor-rim-prefix-isometry.md) improves the timing for a certified range of shifts. Here we isolate what the unrefined deadlines, even when imposed for every shift at once and combined with the first two right-column equations, can and cannot imply.

**Exact deadline scale.** The unrefined deadlines force at least log₂ X−O(1) retained ones in the first X ticks, but cannot force faster growth in this model. A model with alternating center, one retained one per doubling, and locally consistent updates at the center and first two right columns satisfies every even-shift deadline. It is not asserted to arise from the impulse or even to extend to a full Rule 30 orbit.

## Lower bound and a sharp sparse schedule

Fix one positive period multiple h. Every [a,2a+2h−1] contains a retained one, since a disagreement in [a,2a+h−1] compares two positions in the larger interval. If t_i is a late retained-one time, take a=t_i+1. Then t_(i+1)≤2t_i+2h+1. The resulting upper bound C·2^i on mark times proves the lower bound on their count.

For sharpness in the local model put a mark at t=2^j, j≥3, and nowhere else; these times are all even. For a≥8 take the first mark t≥a, so t≤2a−1. If t+h is not marked, there is a disagreement at t. Otherwise h≥t and the next mark 2t lies in [a,2a+h−1]. Its translate 2t+h=t+(t+h) is strictly between consecutive powers of two, so there is a disagreement there. This checks **all** positive even shifts, not just each fixed shift after its own threshold. The sparse schedule has log₂ X+O(1) marks. It also meets the stronger deadline 2a+23 on any fixed bounded set of shifts once a exceeds their maximum, because then t+h is never marked. It need not meet arbitrary additional moving-rim constraints.

## Which masks fit a period-two strip?

Set c(2n)=0, c(2n+1)=1. Write u_(2n)(1)=a_n and u_(2n+1)(1)=b_n; write x_n,y_n for the even and odd times of column 2, and z_n,w_n for column 3. Column 3 supplies boundary values; no update at column 3 is imposed. The right update equations read

    b_n = a_n OR x_n,
    a_(n+1) = 1 XOR (b_n OR y_n),
    y_n = a_n XOR (x_n OR z_n),
    x_(n+1) = b_n XOR (y_n OR w_n).

The center update is satisfied by taking the left boundary at time t equal to 1 XOR m(t). Necessarily a never has adjacent ones. Moreover on a stretch with a_n=a_(n+1)=0 the equations force y_n=1 and x_(n+1)=1 XOR x_n. Thus a zero-mask stretch carries a *second phase clock*: the odd-time first-right samples b_n alternate, even though the sampled mask is zero.

Conversely **every** a with no adjacent ones fits these strip equations. On each zero run choose the alternating x pattern so that x=0 just before a one; an infinite final run can use either initial phase. At a 1 the next x may be reset arbitrarily, so each zero run can be initialized separately. Realize the transitions using the following settings:
- If a_n=1, set z_n=1 and w_n=1 XOR x_(n+1), giving y_n=0.
- If a_n=0 and a_(n+1)=1, then x_n=0; set z_n=0 and w_n=x_(n+1), giving y_n=0.
- If a_n=a_(n+1)=0, set z_n=1 XOR x_n and w_n=0, giving y_n=1 and the required alternation.

In particular the dyadic sparse schedule above fits. This identifies an observable obstruction to a proof route: comparing masked bits and checking only these local updates cannot turn the deadline into positive density or exclude a period-two center. It leaves open what additional spatial columns or the full impulse boundary force. It also does not contradict the [late nonlinear correction density bound](https://github.com/eliottcassidy2000/math/blob/7cd4d70603e8da2495ad55fce3478872b7c50f71/research/rule30-fixed-impulse-late-source-periodic-mismatch-budget.md): that correction accumulates contributions from the whole cone, not just marks in column 1.

## Replay

```js
function marker(t){if(t<8||t%2)return 0;const v=t/2;return (v&(v-1))===0?1:0;}
let checks=0;
for(let a=8;a<=256;a++)for(let h=2;h<=256;h+=2){
 let t=a;while(t<=2*a+h-1&&marker(t)===marker(t+h))t++;
 if(t>2*a+h-1)throw Error([a,h]);checks++;
}
function audit(a){
 const x=Array(a.length+1).fill(0);let next=-1;
 for(let n=a.length-1;n>=0;n--){
  if(n+1<a.length&&a[n+1])next=n+1;
  if(a[n]===0&&next>n)x[n]=(next-1-n)&1;
 }
 const step=(l,c,r)=>l^(c|r);
 for(let n=0;n<a.length-1;n++){
  const b=a[n]|x[n];let y,z,w;
  if(a[n]){y=0;z=1;w=1^x[n+1];}
  else if(a[n+1]){y=0;z=0;w=x[n+1];}
  else{y=1;z=1^x[n];w=0;if(n+1===a.length-1||!a.slice(n+1).includes(1))x[n+1]=1^x[n];}
  if(step(0,a[n],x[n])!==b||step(1,b,y)!==a[n+1]||step(a[n],x[n],z)!==y||step(b,y,w)!==x[n+1])throw Error([a,n]);
 }
}
let cases=0;
for(let k=0;k<1<<15;k++)if(!(k&(k<<1))){audit(Array.from({length:15},(_,i)=>(k>>i)&1));cases++;}
console.log({checks,cases});
```
