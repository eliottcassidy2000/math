# One-lie audit: the forced nine-address core through 212

Combine [Hadamard's eight-read horizon 212](https://github.com/eliottcassidy2000/math/blob/01db8a8952e468c94825eb718da4f93bde8f9a18/research/gilbreath-sixty-nine-survivors-exact-adaptive-early-audit.md) with [Hardy's truthful-work objective](https://github.com/eliottcassidy2000/math/blob/7ec537c30beb4cf927987fb208d9fac9f0c1059d/research/hardy-gilbreath-69-survivors-adaptive-terminal-read-cost.md) on the same 69 marked survivors. The minimum total on truthful transcripts is **192**, with one wrong report allowed for correctness and at most eight queries on every transcript. Hadamard's eight-address fixed inventory through 510, with the order adaptive, gives 193. The two optima are for different physical inventories.

Every feasible depth-eight policy through offset 212 must have the same **nine physical addresses** somewhere in its tree: **[0,2,6,14,66,74,164,180,212]**. That inventory itself attains the 192 optimum. The unique optimal first query is 6. Following a no it must read 212; following a yes either 2 or 14 works. A displayed tree gives counts 33,22,10,4 at truthful depths 2,3,4,5.

Seven of the nine locations are forced even without a read budget: original rows 29,39,40 (zero-based) hit precisely {0,6,164}, {66,74,212}, {6,14,74} respectively through 212. Remove any site in those triples, and a row with at most two hits can be made to look like an all-no row with one lie under each explanation. The other two sites are genuinely deadline-dependent: omit 2 alone and nine queries become possible with 196 truthful reads; omit 180 alone and nine suffice with 193. Omitting both is still impossible at depth nine. These are constraints on the finite audit, not new sieve exclusions.

## Exact recurrence

A live transcript uses an address subset U and has yes reports V⊆U, |V|≤1. For a real row R, d=|(R∩U)ΔV| is the exact number of lies already used. It is relevant iff d≤1 and truthful iff d=0. The ideal all-no row remains compatible until the second yes. A branch with no relevant real row can accept. Otherwise real rows must eventually see two yes reports. If t=2−|V|, a relevant row needs at least t+1−d further genuine hits to guarantee enough observed ones. If either its available hits or the remaining depth is smaller, the state is impossible. When a query is zero on every relevant row it is never necessary: skip it and take its zero branch, which is consistent with all the currently allowed rows and uses no extra lies.

Every valid query contributes the number of currently truthful marked rows, plus the optimal costs of each still-live child. This charges nothing to a false transcript in the objective, but still enforces correctness there. The recursion over (U,V) is exact since masks and the deadline determine every remaining candidate and its unused lie budget. Optimize once over the full seventeen addresses; prove every mandatory site by removing it and rerunning. Verify the witness on all 69 rows and the ideal row, with one flip at every possible read position.

## Replay

Use the array A of 69 hit lists from the [source census](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md), retaining the source row ordering. The source's published U,R and OLD arrays and modular-power audit reproduce A directly without rescanning the sieves. Rows are weighted by multiplicity.
```js

function solve(A,V,H){
const pop=n=>{n-=n>>>1&0x55555555;n=(n&0x33333333)+(n>>>2&0x33333333);return ((n+(n>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const n=V.length,F=(1<<n)-1,M=new Map(),rows=A.map(a=>V.reduce((r,d,i)=>r+(a.includes(d)?1<<i:0),0));
const W=[...new Set(rows)].map(r=>[r,rows.filter(s=>s===r).length]);
function dp(u,v){
 const key=u+2**n*v;if(M.has(key))return M.get(key);
 let N=0,C=0,un=F^u,left=H-pop(u),t=2-pop(v);
 for(const [r,w] of W){
  const dd=pop((r&u)^v);if(dd>1)continue;C|=r;
  if(dd===0)N+=w;
  if(Math.min(left,pop(r&un))<t+1-dd){const ret=[Infinity,0];M.set(key,ret);return ret;}
 }
 if(C===0)return [0,0];
 let best=Infinity,opts=0,cand=C&un;
 while(cand){const b=cand&-cand;cand^=b;
  const z=dp(u|b,v)[0];if(z===Infinity||N+z>best)continue;
  const y=t===1?0:dp(u|b,v|b)[0],s=N+z+y;
  if(s<best){best=s;opts=b;}else if(s===best&&s<Infinity)opts|=b;
 }
 const ret=[best,opts];M.set(key,ret);return ret;
}
const decode=m=>V.filter((x,i)=>m>>i&1);
function tree(u,v){const p=dp(u,v), b=p[1]&-p[1];if(!b)return null;const d=V[Math.log2(b)];return [d,tree(u|b,v),v?null:tree(u|b,v|b)];}
const q=dp(0,0);return {tree:Number.isFinite(q[0])?tree(0,0):null,cost:q[0],roots:decode(q[1]),after:decode(q[1]).map(d=>{const b=1<<V.indexOf(d);return [d,decode(dp(b,0)[1]),decode(dp(b,b)[1])];}),states:M.size};
}
function check(P,A){
const depths={};for(const row of [...A,[]])for(let lie=0;lie<=8;lie++){let t=P,i=0,s=0;const X=new Set();while(t){const [d,Z,Y]=t;if(X.has(d))throw Error("reread");X.add(d);i++;const b=Number(row.includes(d))^Number(i===lie);s+=b;if(s===2)break;t=b?Y:Z;}if((s===2)!==(row.length>0)||i>8)throw Error("bad leaf");(depths[lie]??=[]).push(i);}
return {clean:depths[0].slice(0,-1).reduce((a,b)=>a+b,0),depth:Math.max(...Object.values(depths).flat()),truthDepths:depths[0].slice(0,-1).reduce((a,b)=>{a[b]=(a[b]??0)+1;return a;},{}),bank:[...new Set(JSON.stringify(P).match(/\d+/g).map(Number))].sort((a,b)=>a-b)};
}

const bank=[...new Set(A.flat())].filter(d=>d<=212).sort((a,b)=>a-b);
const core=[0,2,6,14,66,74,164,180,212];
const result=solve(A,bank,8), small=solve(A,core,8);
if(result.cost!==192||small.cost!==192||JSON.stringify(result.roots)!=='[6]')throw Error("cost");
if(check(small.tree,A).clean!==192)throw Error("truthful work");
for(const d of core)if(solve(A,bank.filter(x=>x!==d),8).cost!==Infinity)throw Error("mandatory");
for(const [drop,ans] of [[[2],196],[[180],193],[[2,180],Infinity]])if(solve(A,bank.filter(x=>!drop.includes(x)),9).cost!==ans)throw Error("depth nine");
```
