# Exact read costs for the 32-append edit cube

On the [28-bit parity-preserving edit cube](https://github.com/eliottcassidy2000/math/blob/23cba9393d3001d93a1ee3eb53b52726a8be6c83/research/heraclitus-gilbreath-depth122-parity-preserving-edit-cube.md), suppose the seed is uniformly random and a read reveals whether one named position was raised by 2. To determine the **exact** first return (139, 140, 141, or 156):

| Read policy | Exact minimum |
|---|---:|
| Fixed bank with no early stop, or adaptive worst case | 12 reads |
| Fixed order, but stop as soon as the answer is forced (mean) | 8954/4096 |
| Adaptive order (mean) | 8698/4096 |

The adaptive mean savings over the best fixed order with early stopping is exactly 1/16 of a read. The 16 other editable coordinates are irrelevant for this decision, so querying them cannot improve the optimum.

## Lower bound and exact programs

The return at 140 is one cylinder that fixes all twelve relevant bits. On its own leaf, omitting any one of those bits would admit the assignment obtained by flipping it, which does not return at 140. This proves the uniform worst-case bound (and the fixed-bank minimum). Reading those twelve plainly suffices.

For the mean, write the exact return function from the source's checked cylinders. Each coordinate has three possible partial-assignment states: unread, read zero, or read one. On a subcube of size 2^k the total remaining read cost is 0 if the answer is constant. Otherwise its optimum is 2^k plus the minimum, over an unread coordinate, of the sum of both child costs. This Bellman recurrence is exact because all leaf words have the same weight. It does not substitute a parity prediction for an integer return.

For a fixed prefix set Q, count the words whose restriction to Q does not yet force an answer. That count is precisely the total incremental charge for reading one more coordinate at that prefix of the common order. Minimize the sum of these charges over chains of prefix sets. The replay gives an optimal fixed order starting 8,9,10,4,7. An adaptive tree can instead check 7 after the shared gates and postpone 4 unless it changes the answer on that branch. This is the same distinction as ordering a fixed syndrome bank versus routing a named query, but the oracle here reads edit coordinates, not triangle incidences.

These optima describe only this synthetic integer-row cube with independent uniform edits. They are not estimates for prime-gap distributions, and when the edit amplitudes vary the twelve-coordinate return rule need not hold.

## Replay

The function returns codes 1,2,3,4 for 139,140,141,156. The original linked decision-diagram proof was also replayed; the cylinders, rather than a fitted classifier, are the input here.

```js
const ids=[4,7,8,9,10,11,12,13,14,15,16,17],n=ids.length,states=3**n;
const P=ids.map((_,i)=>3**i),H=new Int32Array(states),Y=new Int8Array(states),choice=new Int8Array(states);
function f(b){
 const at=j=>b>>ids.indexOf(j)&1;
 if(!at(4)&&at(7)&&at(8)&&!at(9)&&at(10))return 1;
 if(at(8)&&at(10)&&at(12)&&at(15)&&!at(9)&&!at(11)&&!at(13)&&!at(14)&&!at(16)){
 if(at(4)&&at(7)&&at(17))return 2;
 if(!at(17)&&(at(4)||!at(7)))return 3;
 }
 return 4;
}
function solve(s,b,k){
 if(Y[s])return;
 if(!k){Y[s]=f(b);return;}
 let best=Infinity,y=0,pin=-1;
 for(let i=0;i<n;i++)if(!(Math.floor(s/P[i])%3)){
  let a=s+P[i],c=a+P[i];solve(a,b,k-1);solve(c,b|(1<<i),k-1);
  if(Y[a]===Y[c]&&Y[a]>0){Y[s]=Y[a];return;}
  const v=(1<<k)+H[a]+H[c];
  if(v<best){best=v;pin=i;}
 }
 H[s]=best;choice[s]=pin;Y[s]=-1;
}
solve(0,0,n);
const tree=(s)=>Y[s]>0?Y[s]:[ids[choice[s]],tree(s+P[choice[s]]),tree(s+2*P[choice[s]])];
const prefix=tree(0);
console.log({num:H[0],den:1<<n,mean:H[0]/(1<<n),prefix});
const N=1<<n, full=N-1, values=Array.from({length:N},(_,b)=>f(b));
const unresolved=new Int32Array(N),F=new Int32Array(N),dirs=new Int8Array(N);
for(let q=0;q<N;q++){
 const patterns=new Uint8Array(N);for(let b=0;b<N;b++)patterns[b&q]|=1<<values[b];
 for(let b=0;b<N;b++){const c=patterns[b&q];if(c&(c-1))unresolved[q]++;}
}
for(let q=full-1;q>=0;q--){
 let best=Infinity;
 for(let i=0;i<n;i++)if(!(q>>i&1)&&F[q|(1<<i)]<best){best=F[q|(1<<i)];dirs[q]=i;}
 F[q]=unresolved[q]+best;
}
const order=[];for(let q=0;q!==full;){const i=dirs[q];order.push(ids[i]);q|=1<<i;}
console.log({fixed:F[0],order});

if(H[0]!==8698||F[0]!==8954)throw Error("query counts");
```
