# The 5·7·11 wheel needs 30 for one added letter, or forty bridges in the 256-wall cycle

Start with raw gaps 6 and 12 and the marked initial collar 4,6. This revisits the [published 14/24 wheel construction](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md). The two-letter maximum 14 and its permanent wall reset survive. The single-letter value needs one qualification: the printed greedy period has 28 gaps of 18, so it is not a tape over {6,12,24}. Under the literal one-new-letter specification the sharp answer is **30**, not 24. All statements are for wheel-compatible tapes, not a consecutive-prime construction.

## A one-letter audit

If a new even gap is not a multiple of 3, it has only one nonzero direction on the two nonzero mod-3 lanes. Hence it can occur at most once; the remaining {6,12} tail eventually stalls. For a new multiple of 6, divide lengths by 6 and use the 385-wheel. From each unit u the directed edges add one of 1,2,d modulo 385 and must land on a unit. Infinite continuation is equivalent to a reachable directed cycle.

For d=3 and d=4 the full unit graphs are acyclic, with maximum path lengths 89 and 145, respectively. The replay detects cycles by DFS and evaluates longest path backwards on the resulting finish order. The old letters and any d≤2 cannot improve d=3. For d=5 we find a cycle of length 184, winding once, with multiplicities 85,65,34 at 1,2,5. It starts at normalized residue 1 and begins with 1. In raw coordinates choose the starting prime-candidate residue p≡6 mod 385, p≡2 mod 3, with p odd. Then p and p−4 both avoid the four wheel primes, so the initial 4 and following 6 are legal. This is a cycle certificate, not a claim about its absolute-difference wall after the initial collar.

## Two letters: the exact price is twenty of each per winding

Use raw {6,10,12,14}; dividing the raw gap by 2 gives step a∈{3,5,6,7}. If p is a raw prime candidate the state is p/2 in the residue ring modulo 1155, so the 480 eligible vertices are exactly its units. A closed walk of winding t has total normalized length 1155t. For each of the two new letters j=5,7 there is an integer vertex potential H_j such that on every named edge u→v of increment a,
 
    1155·1_(a=j) −20a + H_j(u)−H_j(v) ≥ 0.
 
Summing gives at least **20t copies of raw 10 and 20t copies of raw 14**. The potential is constructed by relaxing negative edge imbalances from zero, then the replay checks every inequality directly. It gives the analogous bounded endpoint correction on an open strip and is independent of the wall. A second checked potential with edge cost 261·1_(a=5 or 7)−40 proves that the minimum asymptotic fraction of new letters, by number of gaps, is **40/261**. There is a reachable 261-gap one-winding cycle attaining it. The exact cycle and potential can be found by [Karp's minimum-mean characterization](https://doi.org/10.1016/0012-365X(78)90011-0); the check of the edge inequalities and the cycle proves the answer independently of implementation of that characterization.

## Sharp dyadic witness retains the wall outcome

Run a length-layer DP from raw residue 23, fixing the first gap to 6, minimizing the number of new letters. A closed length-256 walk can only wind once since 256·7<2·1155. The lower bound above is 40. The DP attains it with raw multiplicities **127,20,89,20** at gaps 6,10,12,14, versus 127,31,67,31 in the earlier witness. Its actual cyclic absolute-difference replay has the same useful marked-wall property: after the first two taps every odd start in {1,3,5,7} is synchronized, it rises to 3 only at depths 3,8,10, and from then on remains 1. The length-256 interior has become zero by row 256 and the even driver is 2, so permanence is exact for this constructed tape. It is still a synthetic wheel tape.

## Replay

```js
function one(d){const M=385, ok=x=>[5,7,11].every(p=>x%p), U=Array.from({length:M},(_,i)=>i).filter(ok);
return (function one(d,start=null){
 const A=[1,2,d],E=Array.from({length:M},(_,i)=>ok(i)?A.filter(a=>ok((i+a)%M)).map(a=>[(i+a)%M,a]):[]); const R=new Uint8Array(M),stk=[],p=[],done=[];let ex;
 function f(u){R[u]=1;stk.push(u);for(const [v,a] of E[u]){if(ex)break;if(R[v]===1)ex=[v,p.slice(stk.indexOf(v)).concat(a)];else if(!R[v]){p.push(a);f(v);p.pop()}}stk.pop();R[u]=2;done.push(u)}
 for(let u of (start===null?U:[start]))if(!R[u]&&!ex)f(u);
 let max=0,long=[];
 if(!ex){const l=new Int32Array(M);for(const u of done){l[u]=Math.max(0,...E[u].map(([v])=>l[v]+1));if(l[u]>max)max=l[u];}long=U.filter(u=>l[u]===max);if(start!==null)max=l[start];}
 return {ex,max,long};
})(d);}
const M=1155,A=[3,5,6,7],ok=x=>[3,5,7,11].every(p=>x%p),U=Array.from({length:M},(_,i)=>i).filter(ok),n=U.length;
const E=U.flatMap(i=>A.filter(a=>ok((i+a)%M)).map(a=>[i,(i+a)%M,a]));
function opt(cost){
  const D=[new Int32Array(M)], B=1e9;
  for(let t=1;t<=n;t++){const r=new Int32Array(M).fill(B);for(const [u,v,a] of E)r[v]=Math.min(r[v],D[t-1][u]+cost(a));D.push(r);}
  let N=B,Q=1;
  for(const v of U){if(D[n][v]===B)continue;let p=-B,q=1;for(let k=0;k<n;k++){if(D[k][v]===B)continue;const x=D[n][v]-D[k][v],y=n-k;if(x*q>p*y){p=x;q=y}}if(p*Q<N*q){N=p;Q=q}}
  const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);const g=gcd(N,Q);N/=g;Q/=g;
  let h=new Int32Array(M);
  for(let t=0;t<n;t++){let change=false;for(const [u,v,a] of E){const d=h[u]+Q*cost(a)-N;if(d<h[v]){h[v]=d;change=true}}if(!change)break;}
  const T=Array.from({length:M},()=>[]);for(const [u,v,a] of E){const d=Q*cost(a)-N+h[u]-h[v];if(d<0)throw Error("potential");if(!d)T[u].push([v,a]);}
  let S=[],P=[],state=new Uint8Array(M),w=null;
  function dfs(u){state[u]=1;S.push(u);for(const [v,a] of T[u]){if(w)return;if(state[v]===1){const i=S.indexOf(v);w=[S[i],P.slice(i).concat(a)];return}if(!state[v]){P.push(a);dfs(v);P.pop();}}state[u]=2;S.pop();}
  for(const u of U)if(!state[u]&&!w)dfs(u);
  if(!w)throw Error("no cycle");return {N,Q,w,hr:[Math.min(...h),Math.max(...h)],tight:T.flat().length};
}
function min256(){
 const n=256,big=1e9,start=23*578%M,after=(start+3)%M;let D=[null,new Int32Array(M).fill(big)];D[1][after]=0;
 const es=E;
 for(let t=2;t<=n;t++){const B=new Int32Array(M).fill(big);for(const [u,v,a] of es)B[v]=Math.min(B[v],D[t-1][u]+Number(a===5||a===7));D.push(B)}
 let v=start,w=[];for(let t=n;t>=2;t--){let e=es.find(([u,w,a])=>w===v&&D[t][w]===D[t-1][u]+Number(a===5||a===7));if(!e)throw Error("path");w.unshift(e[2]);v=e[0];}w.unshift(3);return {opt:D[n][start],w};
}
const ck=x=>{if(!x)throw Error("wheel check failed")};
const d3=one(3),d4=one(4),d5=one(5);
ck(!d3.ex&&d3.max===89&&!d4.ex&&d4.max===145);
const [v5,w5]=d5.ex;ck(v5===1&&w5[0]===1&&w5.length===184&&w5.reduce((a,b)=>a+b,0)===385);
const r=opt(a=>+(a===5||a===7));
ck(r.N===40&&r.Q===261&&r.w[1].length===261);
for(const item of [5,7]){
 let h=new Int32Array(M);
 for(let t=0;t<n;t++){let ch=false;for(const [u,v,a] of E){
  const b=h[u]+1155*Number(a===item)-20*a;if(b<h[v]){h[v]=b;ch=true;}
 }if(!ch)break;}
 ck(E.every(([u,v,a])=>1155*Number(a===item)-20*a+h[u]-h[v]>=0));
}
const [start,w]=r.w, seen=new Set([((23*578)%M+3)%M]);let agenda=[...seen];
for(let i=0;i<agenda.length;i++)for(const [u,v] of E)if(u===agenda[i]&&!seen.has(v)){seen.add(v);agenda.push(v);}
ck(seen.has(start));
const z=min256();ck(z.opt===40&&z.w.length===256&&z.w.reduce((a,b)=>a+b,0)===1155);
const hist=z.w.reduce((a,b)=>(a[b]=(a[b]??0)+1,a),{});
ck([hist[3],hist[5],hist[6],hist[7]].join()==="127,20,89,20");
let a=4,walls=[1,3,5,7],H=z.w.slice(),hot=[];
for(let t=0;t<256;t++){
 walls=walls.map(x=>Math.abs(x-a));if(t>=1){ck(walls.every(x=>x===1||x===3));if(walls[0]===3)hot.push(t+1);}
 a=Math.abs(a-2*H[0]);H=H.map((x,j)=>Math.abs(x-H[(j+1)%H.length]));
}
ck(hot.join()==="3,8,10"&&H.every(x=>x===0)&&a===2&&walls.every(x=>x===1));
console.log({oneLetter:30,lower24Max:d4.max,frequency:[r.N,r.Q],hist,hot});
```
