# Alternating raw-label guards are within one read of localization

Generalize the [five-band mod-192 guard](https://github.com/eliottcassidy2000/math/commit/8dfd9aedf4f5763fe1b0799274857bf81f4626f3): the hidden index is one of n consecutive ordered bands with alternating verdicts, any threshold is readable, and at most one response is wrong. Write Q(n) for the optimal adaptive verdict cost and L(n) for the optimal adaptive identification cost of the band, not of a placement inside it.

**Theorem.** Q(n)≤L(n)≤Q(n)+1. More generally, after any fixed transcript allowing at most e lies, if the surviving candidates all have the same verdict and there are k of them, each has already paid for at least k−1 lies. In particular k≤e+1.

To prove the transcript assertion, fix the received path, so each query and its recorded answer is fixed. For a candidate x let f(x) count its disagreements with that path. A threshold gives one upward or downward step in f. In each gap between successive surviving same-verdict candidates, an opposite-verdict candidate occurs and is infeasible, so f must rise and fall across the gap. For a given surviving x, every earlier gap supplies an upward step whose recorded answer still disagrees at x; every later gap supplies a downward step whose recorded answer already disagrees at x. These charges use distinct query positions, giving f(x)≥k−1. For e=1, a two-candidate verdict leaf therefore has used the lie under either possible input; one clean cut distinguishes them. No third candidate is possible. This is a reduction from any verdict tree, not just the optimal one.

**Asymptotic price.** For fixed padded depth q, each actual band has q+1 possible received transcripts (no lie or exactly one, at any specified read). Each of the n truthful transcripts supports one band only. Other terminal transcripts can support at most two bands as above. Hence
```
n(q+2) ≤ 2^(q+1).
```
Conversely, n(q+1)≤2^(q−2) suffices for exact localization. With r reads left let A be the zero-lie candidates, B the one-lie candidates, and W_r=(r+1)|A|+|B|. The weights of two children sum to W_r. Sweeping a threshold to the right changes the left-child weight in jumps of r−1 at A or 1 at B. It starts and ends on opposite sides of half the weight, so choose a threshold giving either child at most W_r/2+(r−1)/2 for r≥3. Constant thresholds may be simulated without information if they are selected. At r=2 this gives
```
W_2 ≤ W_q / 2^(q−2) + Σ_(r=3)^q (r−1)/2^(r−2) < 4.
```
Thus there is either just one zero-lie candidate, or at most three spent-lie candidates separable by two clean comparisons. Both verdict and localization therefore cost log₂n+log₂log₂n+O(1). Fixed nonadaptive costs exactly 3(n−1) for either goal, since the only cut that distinguishes an adjacent pair must appear at least three times. This is about the ordered synthetic observer, not an infinite prime-row theorem.

**Exact initial frontier.** The two adaptive optima agree throughout n=2,…,21: 3 at n=2; 5 at n=3,4; 6 at n=5…7; 7 at n=8…12; 8 at n=13…21. Agreement at larger n is not asserted.

```js
function budget(n){
 const all=(1<<n)-1,bad=0xAAAAAAAA&all,good=all^bad,W=1<<n;
 const cuts=Array.from({length:n-1},(_,i)=>(1<<(i+1))-1),memo=new Map();
 const pop=x=>x.toString(2).replaceAll("0","").length;
 function can(a,b,k,loc){
  const t=a|b;
  if(loc?!(t&(t-1)):(!(t&bad)||!(t&good)))return true;
  if(!k)return false;
  const key=(a*W+b)*64+k*2+loc;
  if(!memo.has(key)){
   const size=pop(t),p=cuts.slice().sort((u,v)=>Math.abs(2*pop(u&t)-size)-Math.abs(2*pop(v&t)-size));
   memo.set(key,p.some(m=>(m&t)&&(t&~m)&&[m,m^all].every(R=>
     can(a&R,(b&R)|(a&(R^all)),k-1,loc))));
  }
  return memo.get(key);
 }
 let d=0;while(!can(all,0,d,0))d++;
 return [d,can(all,0,d,1)?d:d+1];
}
for(let n=2;n<=21;n++){
 const want=n===2?3:n<=4?5:n<=7?6:n<=12?7:8;
 if(budget(n).join()!==[want,want].join())throw Error(n);
}
```

Compare the [reference-only repeated XOR observer](https://github.com/eliottcassidy2000/math/commit/49da8544808855eea8c65a51a0c6e0a582955fc0): it can use arbitrary subsets rather than interval cuts. Neither complexity can be transferred between those menus without preserving the query geometry.
