# One larger Gilbreath alphabet: exact extreme-symbol erosion and a sharp even-depth horizon

The [three-symbol tape theorem](https://github.com/eliottcassidy2000/math/commit/b66d80075318832b90c73b5666ca1201024d1fb5) has a complete state count. Adding the symbol 3 changes the inference, but a weaker reset persists and yields an all-depth bound on how long two histories can hide their difference. This is a fixed-depth absolute-difference transducer on a finite alphabet, not the full prime-started Gilbreath problem.

## Extreme symbols cannot cross an interior input

For any integer M≥2, an absolute-difference window initially in {0,…,M} produces M only if **every input is an extreme symbol** 0 or M. In addition, if there is exactly one nonextreme symbol and it is at an endpoint, the output is nonextreme. To prove both facts inductively, an all-extreme child stays in {0,M}; a child with a single nonextreme endpoint stays nonextreme by taking differences with 0 or M. If both overlapping children have nonextreme inputs, both give at most M−1, so their difference does too. If only one has a nonextreme input then it can have only one, at the exclusive endpoint, reducing to the second case.

## Last distinguishing output for the four-symbol tape

A history consists of h inputs; a continuation emits h outputs that may depend on that history. Call the horizon the worst, over distinguishable history pairs, of the earliest output index which *some* continuation can use to separate them.

For every h≥3 the horizon is at least h−1. Take histories
```
0^(h−3) 1 0 2     versus     0^(h−3) 1 2 2 .
```
After the first difference row the histories differ at exactly one position j=h−2, with values 2 versus 0; their identical left neighbor is 1. The column to their right starts at the original final 2. It can never produce 3 by the extreme-symbol lemma. As the dynamics continue, if that right column is even, it keeps the differing values at j in {0,2} and the left neighbor at 1. If it is 1, it erases the difference at j. So the difference never spreads left, for any continuation. An all-zero continuation keeps the right column at 2 and preserves the difference through the output at j. Thus the first possible separation is at output h−1.

For every **even h≥4**, the horizon is exactly h−1. It suffices to recover the history's last symbol b from the penultimate output as a function of future inputs, because the final output uses only b from the history. Write the last two symbols as a,b. Use continuations beginning c,d, then an arbitrarily long constant e. After the first row, their relevant content is the four-vector of absolute differences of a,b,c,d,e with zero right boundary. On four-vectors let T be absolute difference with zero right boundary. The finite checks below show T^10=T^6 on all 256 states, and that the penultimate output signatures for h=4,6,8,10 identify b. The identity propagates the last two checks to all larger even h. Therefore a pair that cannot be distinguished by h−1 outputs has the same last symbol and will never be distinguished. The claim for arbitrary larger odd h is left open (h=3,5,7,9 are checked below).

```js
const step=x=>x.map((v,i)=>Math.abs(v-(x[i+1]??0)));
function iter(x,h){while(h--)x=step(x);return x;}
for(let i=0;i<256;i++){
 const w=Array.from({length:4},(_,j)=>(i>>(2*j))&3);
 if(String(iter(w,10))!==String(iter(w,6)))throw Error("period");
}
for(const h of [4,6,8,10]){
 const M=new Map();
 for(let a=0;a<4;a++)for(let b=0;b<4;b++){
  let sig="";
  for(let c=0;c<4;c++)for(let d=0;d<4;d++)for(let e=0;e<4;e++){
   const x=[a,b,c,d,e];
   sig+=iter(x.slice(1).map((v,i)=>Math.abs(v-x[i])),h-1)[0];
  }
  if(M.has(sig)&&M.get(sig)!==b)throw Error("last bit");
  M.set(sig,b);
 }
}
```

## Exact finite state counts

Deterministic partition refinement on all 4^h shift histories gives:

| h | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| States | 4 | 14 | 44 | 128 | 350 | 914 | 2298 | 5608 | 13346 |
| Horizon | 1 | 2 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |

These state counts do not assume a pattern beyond the finite search. The refinement uses the four (next output, next class) pairs, beginning with one class; after j steps classes agree exactly on all continuations of length at most j. Stability gives the minimal steady-state transducer. A direct replay is:

```js
function check(h){
 const n=4**h, base=4**(h-1);
 let f=Uint8Array.from([0,1,2,3]);
 for(let k=1;k<=h;k++){
  const m=4**k,p=f;
  f=Uint8Array.from({length:4*m},(_,i)=>Math.abs(p[i>>2]-p[i%m]));
 }
 let classes=new Int32Array(n), count=1,j=0;
 for(;;){
  let M=new Map(),next=new Int32Array(n);
  for(let i=0;i<n;i++){
   let s="";
   for(let a=0;a<4;a++)s+=f[4*i+a]+":"+classes[4*(i%base)+a]+",";
   if(!M.has(s))M.set(s,M.size);
   next[i]=M.get(s);
  }
  if(M.size===count)return [count,j];
  classes=next;count=M.size;j++;
 }
}
for(let h=1;h<=9;h++)console.log(h,check(h));
```
