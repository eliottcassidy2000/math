# Width 52: exact clean latency of the optimal one-lie feedback decoder

[Lagrange’s conditioned search](https://github.com/eliottcassidy2000/math/blob/9aa34c538fdba1a9a88e2466037f255af819320c/research/gilbreath-width52-conditioned-noisy-adaptive-cost-at-first-deadlines.md) established the exact seven-read adaptive budget for one lie by append 26, with both products, the two parity collars and the old apex parity supplied. Fixed schedules need nine. Optimize the *honest* transcript while retaining the seven-read, append-26 guarantee under one lie:

- Every one of the 462 exact relative fibers admits a policy that stops on every clean trace in **at most six reads, by append 23**.
- Five clean reads are impossible on 61 fibers, even giving them the full deadline 26.
- A clean deadline of 22 is impossible on nine fibers, even allowing all seven reads on the clean path.
- Hence both improvements are simultaneously optimal, not two separately attained bounds.

The clean claim is about transcripts with no wrong report. The decoder does not get a flag telling it the transcript is clean; a stopping leaf still certifies a unique mask under the one-lie promise. This differs from the [marked simplex clean-latency question](https://github.com/eliottcassidy2000/abstract-structures/blob/96e51c412784d58a41b1a0b74491c4b95ae87d45/concepts/exact-vs-noisy-traces/marked-simplex-adaptive-threshold-budget.md#clean-latency-is-simultaneously-optimal): here there are multiple possible clean marks and the read menu thins as time passes.

## Finite recurrence

Given an exact input fiber and its ordered columns, let S be the candidates with zero disagreements and U those with exactly one. If at most one candidate survives in S∪U, stop, including infeasible transcripts. Otherwise retain the next time address, total reads left, and clean reads left. Before the clean cutoff, any future observation on an honest branch is still available; if S is nonempty and the clean deadline or clean read count is exhausted, this state fails. If S is empty the clean restrictions cease to apply.

For a read whose reported bit selects the subset B, the update is
```
S' = S intersect B
U' = (U intersect B) union (S minus B).
```
Try future reads in time order until a choice succeeds on both answers. A column constant on all live candidates can be skipped: its common answer leaves the candidate state unchanged, so a policy winning with that query also wins by skipping it and implementing its common-answer continuation. Two safe prunings: when r reads remain, `|S|(r+1)+|U|≤2^r` is necessary because distinct labeled candidates occupy disjoint leaves, with shorter leaves padded to depth r. For each live pair one also needs at least one more separating future column than their combined remaining lies, since the adversary can otherwise allocate discrepancies between the two candidates. Both bounds remain valid for feedback.

The 462 relative fibers are those of [Ramanujan’s compatible-trade census](https://github.com/eliottcassidy2000/math/blob/a8b3b3d6249b060aebc312915e49a942804c9083/research/ramanujan-gilbreath-width52-product-conditioned-apex-deadline.md); normalizing a fiber by one known representative merely complements known answers. The counts below include all these relative fibers, not just the largest ones.

| Clean reads allowed | Clean append deadline | Feasible relative fibers (out of 462) |
|---:|---:|---:|
| 4 | 26 | 85 |
| 5 | 26 | 401 |
| 6 | 26 | 462 |
| 7 | 22 | 453 |
| 6 | 22 | 453 |
| 6 | 23 | 462 |

This is a prepared parity-mask recovery result and does not reconstruct unsigned integer heights or prove that a width-52 candidate fiber is realized on consecutive primes.

## Replay extension

Use the width-52 census linked above through `const d=prep(R,52)`; then run the following. All probe indices here are consecutive physical append times, not same-phase replacements.

```js

const pc=Array.from({length:2048},(_,i)=>i.toString(2).replace(/0/g,"").length);
function adaptive(F,T,K,C,cleanTime=T){
 const full=(1<<F.n)-1, H=F.H.slice(0,T).map(h=>h^(((h&1)!==0)?full:0));
 const pair=Array.from({length:T+1},()=>new Uint8Array(F.n*F.n));
 for(let j=T-1;j>=0;j--){pair[j].set(pair[j+1]);for(let a=0;a<F.n;a++)for(let b=a+1;b<F.n;b++)if(((H[j]>>a)^(H[j]>>b))&1)pair[j][a*F.n+b]++;}
 const z=new Map();
 function go(S,U,j,k,l){
   if(pc[S|U]<2)return true;
   if(S&&(l===0||j>=cleanTime))return false;
   if(!S)l=0;
   k=Math.min(k,T-j);
   if(k===0||pc[S]*(k+1)+pc[U]>2**k)return false;
   const key=(((j*10+k)*10+l)*2048+S)*2048+U;
   if(z.has(key))return z.get(key);
   for(let a=0;a<F.n;a++)if((S|U)&(1<<a))for(let b=a+1;b<F.n;b++)if((S|U)&(1<<b)){
     if(pair[j][a*F.n+b]<1+((S>>a)&1)+((S>>b)&1)){z.set(key,false);return false;}
   }
   for(let i=j;i<(S?Math.min(T,cleanTime):T);i++){
      const mask=H[i];if(!((S|U)&mask)||!((S|U)&(full^mask)))continue;
      const s1=S&mask,u1=(U&mask)|(S&~mask),s0=S&~mask,u0=(U&~mask)|(S&mask);
      if(go(s0,u0,i+1,k-1,Math.max(0,l-1))&&go(s1,u1,i+1,k-1,Math.max(0,l-1))){z.set(key,true);return true;}
   }
   z.set(key,false);return false;
 }
 const yes=go(full,0,0,K,C);
 return {yes,nodes:z.size};
}

for(const [C,U,want] of [[4,26,85],[5,26,401],[6,26,462],[7,22,453],[6,22,453],[6,23,462]]){
  const got=d.Z.filter(F=>adaptive(F,26,7,C,U).yes).length;
  if(got!==want)throw Error([C,U,got,want]);
  console.log(C,U,got);
}
```
