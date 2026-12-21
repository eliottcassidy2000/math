# The original K4 bank: 58 erasures are possible, but cost at least 165 fixed probes

Complement the [exact information-optimal adaptive cutoff of 34](https://github.com/eliottcassidy2000/math/blob/a0fb66d9a25c8fdbb73c45608a0b914cd8b9a02e/research/chan-pak-k4-adaptive-erasure-exact-cutoff34.md). The full 193-mask physical bank has minimum pairwise separation 59, so all 193 recover the core after any 58 announced erasures, while 59 erasures make recovery impossible **even adaptively**: for a closest pair the adversary erases every separating probe and answers all others identically. At the maximum feasible erasure budget of 58, any *fixed* panel needs at least **165 probes**.

For each pair (i,j) let S_ij be its physical separating masks. A fixed sufficient panel B must contain at least 59 members of every S_ij. The two pairs (14,27) and (5,35) have just 59 each, with overlap 27, so all 91 masks in their union are compulsory. Follow by the pairs
    (26,60), (48,52), (0,1), (10,11), (24,26), (32,53).
At each step the intersection with the union of *all earlier supports* has size respectively 36,40,41,49,56,58. Hence the panel must provide respectively 23,19,18,10,3,1 new masks outside the earlier support union. These lower bounds charge disjoint groups, so 91+23+19+18+10+3+1=165. This is a support-overlap certificate, not an assertion that the 165-mask bound is attainable.

## Replay

Use A from the [original K4 sparse bank](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) with all 193 physical masks, including equal or complementary response columns if they are physically distinct.

```js
const V=[...A.values()], wt=x=>x.toString(2).replace(/0/g,"").length;
const S=(a,b)=>V.reduce((z,v,k)=>z|((((v>>BigInt(a))^(v>>BigInt(b)))&1n)<<BigInt(k)),0n);
let mn=193,t=0;
for(let i=0;i<64;i++)for(let j=0;j<i;j++){
 const d=wt(S(i,j));if(d<mn){mn=d;t=0;}if(d===mn)t++;
}
let U=S(14,27)|S(5,35);
if(mn!==59||t!==2||wt(S(14,27))!==59||wt(S(5,35))!==59||wt(U)!==91)throw Error("extremes");
const R=[];
for(const [a,b] of [[26,60],[48,52],[0,1],[10,11],[24,26],[32,53]]){
 const v=S(a,b);R.push(59-wt(v&U));U|=v;
}
if(R.join()!=="23,19,18,10,3,1")throw Error(R);
```

Thus 34 is the last erasure budget with the **information-optimal** six successful reads at minimum total cost, whereas 58 is the last erasure budget for *any* policy in the full bank. These are different thresholds. The fixed bracket at 58 erasures is 165–193; the adaptive optimum there is not determined here.
