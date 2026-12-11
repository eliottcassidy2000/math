# Sharp spatial span for parity-controlled Rule 30 latches

2026-12-11. Euler separated number of observed parity bits from maximum number of cells in a parity mask. There is a third resource, the maximum **span** of any used mask: the length of the smallest consecutive interval containing its support. The exact span bounds on the six-cell adversarial-right crop are:

| deadline | max pulses | max reads | least possible max span | achievable using at most this many cells per query |
|---:|---:|---:|---:|---:|
| 6 | 2 | 5 | 4 | 2 |
| 8 | 1 | 4 | 6 | 4 |
| 9 | 1 | 3 | 5 | 3 |
| 10 | 1 | 3 | 2 | 2 |

In the deadline-8 row, the first query is uniquely cells {1,2,4,5} and it must be read at tick zero, with left input zero on both outcomes. That query has span five, but **a later query must span the entire crop**, hence touch both endpoints. This necessity is not a mask-weight obstruction. The four earliest deadline-6 resources can be attained together by starting with cells 2 and 4, again followed by zero on either answer. The width-six negative results do not constrain extra sensors on a wider control strip; the positive results do embed unchanged.

The belief-game replay below allows each action and read choice to depend on all previous results. For a restricted bank it checks both the successful upper tuple and failure at one smaller span even with all weights allowed. Full-state reachability is used only as a negative prune, except at pulse budget zero where the sole available suffix is fixed. It also excludes waiting at tick zero in the first three rows with completely unrestricted parity.

```js
const W=6,N=1<<W,H=N>>1,M=N-1;
const states=Array.from({length:N},(_,i)=>i);
const bits=states.map(i=>1n<<BigInt(i)), ix=new Map(bits.map((b,i)=>[b,i]));
const mask=states.reduce((s,i)=>s|bits[i],0n);
const G=states.reduce((s,i)=>(i&7)===5?s|bits[i]:s,0n);
const ones=Array.from({length:W},(_,i)=>states.reduce((s,j)=>j>>i&1?s|bits[j]:s,0n));
const rows=[0,1].map(L=>states.map(s=>{
  const y=(((s<<1)|L)^(s|(s>>>1)))&M;
  return bits[y]|(s&H?0n:bits[y^H]);
}));
function step(S,L){
  let T=0n;while(S){let b=S&-S;S^=b;T|=rows[L][ix.get(b)];}return T;
}
const good=S=>!(S&~G);

const full=[[G,G,G]];
for(let h=1;h<=12;h++){
  const a=[G,G,G];for(let p=0;p<=2;p++)for(const s of states)
    for(let L=0;L<=Math.min(1,p);L++)if(!(rows[L][s]&~full[h-1][p-L]))a[p]|=bits[s];
  full.push(a);
}
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const all=states.slice(1).map(i=>[i,states.reduce((s,j)=>pc(j&i)%2?s|bits[j]:s,0n)]);
function setup(ok){
 const M=all.filter(([x])=>ok(x)),memo=new Map();
 function win(S,h,p,r){
  if(good(S))return true;
  if(!h||(S&~full[h][p]))return false;
  if(!p)return true;
  r=Math.min(r,h);
  const key=(((S<<4n|BigInt(h))<<2n|BigInt(p))<<4n)|BigInt(r);
  if(memo.has(key))return memo.get(key);
  const act=(B,k)=>win(step(B,0),h-1,p,k)||win(step(B,1),h-1,p-1,k);
  let yes=act(S,r);
  if(r&&!yes)for(const [,C] of M){const A=S&~C,B=S&C;if(A&&B&&act(A,r-1)&&act(B,r-1)){yes=true;break;}}
  memo.set(key,yes);return yes;
 }
 function first(h,p,r){
   const A=(B,L)=>win(step(B,L),h-1,p-L,r-1);
   return M.flatMap(([x,C])=>{const v=[0,1].flatMap(l=>[0,1].flatMap(k=>A(mask&~C,l)&&A(mask&C,k)?[[l,k]]:[]));return v.length?[[x,v]]:[]});
 }
 return {win,first};
}
const span=x=>32-Math.clz32(x)- (31-Math.clz32(x&-x));

for(const [h,p,r,s,w,first] of [
 [6,2,5,4,2,10],[8,1,4,6,4,27],[9,1,3,5,3,26],[10,1,3,2,2,-1]
]){
 const upper=setup(x=>span(x)<=s&&pc(x)<=w);
 if(!upper.win(mask,h,p,r))throw Error("upper "+h);
 if(setup(x=>span(x)<s).win(mask,h,p,r))throw Error("span "+h);
 if(first>=0&&JSON.stringify(upper.first(h,p,r))!==JSON.stringify([[first,[[0,0]]]]))throw Error("first upper "+h);
 if(first>=0){
   const A=setup(x=>true);
   for(let l=0;l<=1;l++)if(A.win(step(mask,l),h-1,p-l,r))throw Error("initial wait "+h);
   if(h===8&&JSON.stringify(A.first(h,p,r))!=="[[27,[[0,0]]]]")throw Error("unique unrestricted initial mask");
 }
}
```
