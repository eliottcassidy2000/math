# Adaptive raw probes with one lie: the exact constant-weight price

The [alternating collar normal form](https://github.com/eliottcassidy2000/math/blob/d10d2ff436ebe7b570348b411ce8345b494e209f/research/gilbreath-alternating-collar-moment-aliases-and-sharp-raw-banks.md) leaves m free gaps and, once the multiset is known, exactly k high gaps, with 0<k<m. Before the wheel test, the exact worst-case number of **adaptive** raw reads with one lie and rereads allowed is
```
m + max(k,m-k).
```
The fixed price is 2m−1. Thus feedback saves min(k,m-k)−1, and its biggest saving is on the balanced slice. This does not claim the same price on the much smaller prime-wheel fibers.

**Upper bound.** Read every gap once. If the reported weight equals k, there was no lie: exactly one wrong bit would change the weight by one. Otherwise the unique wrong report occurred in the reported majority surplus group, i.e. among the k+1 positions reported high for an observed excess, or among the m−k+1 positions reported low for a deficit. The lie is already spent. Reread all but one of that group if needed; the final position follows by exclusion. This adds at most max(k,m−k) reads.

**One-hot lower bound.** With a single high gap among r candidates, r>=2, follow a transcript of zeros. Every item read at most once is still possible. The first time only one is possible takes at least 2r−2 reads. If the proposed worst-case budget is 2r−2, equality forces the remaining candidate to be unqueried and each other item to have exactly two reads. On the final read, change the answer to one. There are then two possible true locations: the newly read position (its first zero was the lie), or the untouched one (the final one was the lie). Therefore 2r−1 is necessary.

**Reduction.** By symmetry take k<=m/2. Reply high on the first k−1 distinct positions queried and on any repeats of those positions. No error has been used. A protocol cannot finish during this stage: many weight-k completions are possible. After k−1 distinct positions have been read, restrict the inputs to those k−1 positions really high with one additional high among the m−k+1 untouched positions. In fact one can now give the algorithm the promise for free. It still needs 2(m−k+1)−1 additional reads in the worst case by the one-hot bound. Add the earlier k−1; the result is 2m−k. When k=1 this is the one-hot game from the start.

This proof distinguishes two kinds of information: the multiset acts as a single error detector, and adaptive repetition is spent only on the sign of the detected error. It requires the multiset to be exact and uses no probes of arbitrary functions of the tape.

## Finite check
```js
const solve=(m,k)=>{
 const pop=x=>{let c=0;while(x){c++;x&=x-1;}return c;};
 let S=Array.from({length:1<<m},(_,i)=>i).filter(x=>pop(x)===k);
 const all=(1n<<BigInt(S.length))-1n,Q=Array.from({length:m},(_,i)=>S.reduce((x,a,j)=>((a>>i)&1)?(x|(1n<<BigInt(j))):x,0n));
 const count=x=>{let c=0;while(x){c++;x&=x-1n;}return c;};
 const memo=new Map();
 function f(A,B,t){
 const n=count(A|B);if(n<=1)return true;if(!t||((t+1)*count(A)+count(B)>2**t))return false;
 const key=A+":"+B+":"+t;if(memo.has(key))return memo.get(key);
 let opts=[];
 for(const X of Q){const Y=all^X,U=A&X,V=(B&X)|(A&Y),W=A&Y,Z=(B&Y)|(A&X);
 if((U===A&&V===B)||(W===A&&Z===B))continue;
 opts.push([Math.max(t*count(U)+count(V),t*count(W)+count(Z)),U,V,W,Z]);}
 opts.sort((a,b)=>a[0]-b[0]);
 const ok=opts.some(([_,U,V,W,Z])=>f(U,V,t-1)&&f(W,Z,t-1));memo.set(key,ok);return ok;
 }
 let t=0;while(!f(all,0n,t))t++;return [m,k,t,memo.size];
};
for(let m=2;m<=8;m++)for(let k=1;k<=m/2;k++){
 const [, ,got]=solve(m,k);
 if(got!==2*m-k)throw Error([m,k,got]);
}
```
