# All attainable distinct pooled fault budgets on the five-band fixture

Follow the [one-lie result](https://github.com/eliottcassidy2000/math/blob/34feb93ff642e54e03cb2ad9669e03ee013624d1/research/gilbreath-mod192-distinct-pooled-two-batch-frontier.md). A canonical pooled report is one of the ten edges on the four named cuts plus the exterior dummy. It may be used at most once per branch (even when erased). The exact table is:
```
lies erasures   fixed  two batches  adaptive
  0      0        2         2          2
  0      1        4         3          3
  0      2        6         4          4
  0      3       10         6          6
  1      0        6         5          5
  1      1       10         7          6
```
No other budgets are feasible: an adjacent opposite pair differs on exactly four canonical reports, so if 2e+s≥4 the adversary can erase and split the differing answers into the two lie budgets along any common adaptive transcript. At one lie plus one erasure the unique two-report opening of a seven-report strategy is [1,2], [2,3]; there are also winning openings of sizes three, four and five. Six cannot work in two batches, even though fully adaptive six is feasible. This is about distinct pooled functions, not physical-label freshness or the all-budget repeated oracle.

Replay: a state stores the five remaining lie allowances, unused reports and remaining erasures. Terminal verdicts may discard impossible transcripts. A final batch works exactly when every surviving opposite pair differs in more reports than its two residual lie allowances plus the remaining erasures. Fully adaptive winning recurses on all feasible replies and an erase branch when available.
```js
const Q=[];for(let l=0;l<5;l++)for(let r=l;r<5;r++){
  let m=((1<<(r+1))-1)^((1<<l)-1);if(m!==31&&!Q.includes(m^31))Q.push(m);
}
const V=[0,1,0,1,0], ids=Q.map((_,i)=>i), R0=e=>V.map(()=>e);
function step(R,j,y){return R.map((r,i)=>Math.max(-1,r-+(y!==(Q[j]>>i&1))));}
function terminal(R){let x=0;R.forEach((r,i)=>{if(r>=0)x|=1<<V[i]});return x!==3;}
const memo=new Map;
function win(R,U,d,s){
  if(terminal(R))return true;if(!d)return false;
  let k=[R.join(),U,d,s].join('|');if(memo.has(k))return memo.get(k);
  for(let j of ids)if(!(U>>j&1)){
    let b=U|1<<j;
    if(win(step(R,j,0),b,d-1,s)&&win(step(R,j,1),b,d-1,s)&&(!s||win(R,b,d-1,s-1))){
      memo.set(k,true);return true;
    }
  }
  memo.set(k,false);return false;
}
function choose(A,k){return k?A.flatMap((a,i)=>choose(A.slice(i+1),k-1).map(B=>[a,...B])):[[]];}
const cache={};function Cs(A,k){return cache[A.join()+'/'+k]??=choose(A,k);}
function good(R,S,t){
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(R[i]>=0&&R[j]>=0&&V[i]!==V[j]
    &&S.filter(k=>((Q[k]>>i)^(Q[k]>>j))&1).length<=R[i]+R[j]+t)return false;
  return true;
}
function branch(H,R,t,P,i=0){
  if(terminal(R))return true;if(i===H.length)return P.some(S=>good(R,S,t));
  return branch(H,step(R,H[i],0),t,P,i+1)&&branch(H,step(R,H[i],1),t,P,i+1)
      &&(!t||branch(H,R,t-1,P,i+1));
}
const T=[];
for(let e=0;e<=1;e++)for(let s=0;s<=3-2*e;s++){
  let a=0;while(!win(R0(e),0,a,s))a++;
  let b=a;outer:for(;b<=10;b++)for(let h=1;h<b;h++)for(let H of Cs(ids,h))
    if(branch(H,R0(e),s,Cs(ids.filter(i=>!H.includes(i)),b-h)))break outer;
  let f=a;while(!Cs(ids,f).some(S=>good(R0(e),S,s)))f++;
  T.push([e,s,f,b,a]);
}
if(JSON.stringify(T)!=='[[0,0,2,2,2],[0,1,4,3,3],[0,2,6,4,4],[0,3,10,6,6],[1,0,6,5,5],[1,1,10,7,6]]')
  throw Error(JSON.stringify(T));
```
