# One old phase change reduces the period-240 Brier bank to 18 primes

[Kaczynski's fixed-phase minimum](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) is 19. Allow at most one surviving old prime to change phase; retain all 21 candidate prime labels, the orders, and the power-of-two model for each guard. The new minimum is **18**. The unique optimal set of labels retains all 15 old primes and the three new labels 257, 97, 673. The unique old prime allowed to move in an optimum is 61681: change its minus/plus phases from (7,27) to (18,38) modulo 40. Discard the three high-order new guards (order 80, 240, 240).

There are four phase assignments in this inventory. In order (257,97,673,61681), their minus phases and least positive odd CRT representatives are:

```
7,15,47,18 : 197474480954973193226374207403259504324313
7,47,15,18 : 274450960342874861370148943468801112225613
15,23,39,18 : 1568154185942842510643511910097034568826773
15,39,23,18 : 1645130665330744178787286646162576176728073
```

The common CRT modulus is 2973432870367815856860212156860722902606370. These representatives exceed all included prime divisors, so they and every larger member of their arithmetic progressions are Brier numbers. This does not bound all Brier banks or all period-240 phase assignments.

All four banks survive any single guard erasure on both signs at **28** of 240 aligned clock readings, up from Euler's [fixed-phase maximum of 26](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md). There are two masks, determined by the phase of 257, with 24 phases in the intersection. In the 18-guard bank, every guard is essential. In particular 61681 is now the sole plus guard at exponents 78 and 198, exactly the two old lift holes. Its six minus marks suffice along with the other guards; the order 80 and 240 repairs are no longer needed. The phase move turns the prime made redundant by the earlier high-order repair into the prime that replaces it.

## Exact exclusion and replay

Enumerate each three-label omission and each one remaining old label to be allowed to move. Every legal unchanged phase appears in that label's free bank too, so this tests *at most* one change. For an odd order a guard can be assigned to either sign, never both; for even order its two signs are half an order apart. Eliminate masked phases contained in another mask for that same prime (permitted for existence only). Bound union size by sum of per-guard capacities, then branch on the remaining signed cell with fewest ways to cover it. A row chosen in a branch cannot be chosen again. Exactly 17100 inventory/old-label pairs are tested; 16292 fail capacity, 808 enter exact search, with 20122 total recursive calls and one winning inventory/old-label pair. Seventeen or fewer cannot work: such a set can be padded to multiple *different* 18-label inventories, assigning any new old labels their unchanged phases. Each padded inventory would have to be the same unique winner.

The final four assignments are obtained by enumerating phase vectors without dominance deletion with all unchanged rows fixed. This separate enumeration avoids losing distinct assignments that coincide on the uncovered cells.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const solve=(K,nmove,stop=false)=>{
const [A,B]=[A,B],N=240,F=(1n<<480n)-1n;
const mask=(d,r,s)=>{let m=0n;for(let i=0;i<N;i++){if(i%d===r)m|=1n<<BigInt(i);if(i%d===s)m|=1n<<BigInt(i+N)}return m};
const old=A.map(([p,d,r,s])=>mask(d,r,s)), all=A.concat(B);
const bank=all.map(([p,d])=>Array.from({length:d},(_,r)=>mask(d,r,d%2?null:(r+d/2)%d)).concat(d%2?Array.from({length:d},(_,r)=>mask(d,null,r)):[]));
const pop=m=>{let n=0;for(;m;m&=m-1n)n++;return n};
let tested=0,capfail=0,exact=0,calls=0,winners=[];
function test(del,mov){
let fixed=0n;for(let i=0;i<15;i++)if(!del.includes(i)&&!mov.includes(i))fixed|=old[i];let H=F^fixed;
let free=mov.concat([15,16,17,18,19,20].filter(i=>!del.includes(i)));
let Q=free.map(i=>{let S=[...new Set(bank[i].map(x=>x&H))];return S.filter(x=>!S.some(y=>x!==y&&(x&y)===x));});
tested++;
if(Q.reduce((a,S)=>a+Math.max(...S.map(pop)),0)<pop(H)){capfail++;return;}
exact++;
const memo=new Set;
function go(U,S){
calls++;if(!U)return [];if(!S)return false;
let key=U.toString(16)+":"+S;if(memo.has(key))return false;
let cap=0;for(let i=0;i<Q.length;i++)if(S>>i&1)cap+=Math.max(...Q[i].map(m=>pop(m&U)));
if(cap<pop(U)){memo.add(key);return false;}
let best=null;for(let z=U;z;z&=z-1n){let b=z&-z,T=[];for(let i=0;i<Q.length;i++)if(S>>i&1)for(let m of Q[i])if(m&b)T.push([i,m]);if(!best||T.length<best.length)best=T;if(!T.length)break;}
for(let [i,m] of best){let v=go(U&~m,S^(1<<i));if(v)return [[free[i],bank[free[i]].findIndex(x=>(x&H)===m)],...v];}
memo.add(key);return false;
}
let hit=go(H,(1<<Q.length)-1);
if(hit)winners.push({del:del.map(i=>all[i][0]),mov:mov.map(i=>all[i][0]),hit:hit.map(([i,j])=>[all[i][0],j])});
}
function comb(n,k,start,S,f){if(!k){f(S);return;}for(let j=start;j<=n-k;j++){if(stop&&winners.length)return;comb(n,k-1,j+1,S.concat(j),f);}}
comb(21,21-K,0,[],del=>comb(15,nmove,0,[],mov=>{if(!mov.some(i=>del.includes(i)))test(del,mov)}));
return {K,nmove,tested,capfail,exact,calls,winners};};
const z=solve(18,1);
if(z.tested!==17100 || z.capfail!==16292 || z.exact!==808 || z.calls!==20122 || z.winners.length!==1 ||
 String(z.winners[0].mov)!=="61681" ||
 String(z.winners[0].del)!=="4278255361,394783681,46908728641") throw Error("inventory");
const fixed=A.filter(row=>row[0]!==61681), ds=[16,48,48,40], ps=[257,97,673,61681], holes=[];
for(let s=0;s<2;s++)for(let e=0;e<240;e++)
  if(!fixed.some(x=>x[s+2]===e%x[1]))holes.push([s,e]);
if(holes.length!==16)throw Error("holes");
const bit=ds.map(d=>Array.from({length:d},(_,r)=>holes.reduce((m,[s,e],i)=>e%d===(r+s*d/2)%d?m|(1<<i):m,0)));
const expected=[[[7,15,47,18],"197474480954973193226374207403259504324313"],[[7,47,15,18],"274450960342874861370148943468801112225613"],[[15,23,39,18],"1568154185942842510643511910097034568826773"],[[15,39,23,18],"1645130665330744178787286646162576176728073"]], ans=[];
const mod=(a,p)=>(a%p+p)%p;
function pow(a,b,p){let r=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)r=r*a%p;return r;}
const full=(1<<holes.length)-1, masks=[];
for(let i=0;i<16;i++)for(let j=0;j<48;j++)for(let k=0;k<48;k++)for(let l=0;l<40;l++){
  if((bit[0][i]|bit[1][j]|bit[2][k]|bit[3][l])!==full)continue;
  const v=[i,j,k,l], rows=fixed.concat(ds.map((d,t)=>[ps[t],d,v[t],(v[t]+d/2)%d]));
  let K=1n,M=2n;
  for(const [p0,d,r,s] of rows){
    const p=BigInt(p0), target=r===null?-pow(2n,BigInt((d-s)%d),p):pow(2n,BigInt((d-r)%d),p);
    K+=M*mod((target-K)*pow(M%p,p-2n,p),p);M*=p;
  }
  if(String(M)!=="2973432870367815856860212156860722902606370")throw Error("modulus");
  ans.push([v,String(K)]);
  const mask=Array.from({length:240},(_,e)=>e).filter(e=>[0,1].every(s=>rows.filter(x=>x[s+2]===e%x[1]).length>=2));
  if(mask.length!==28)throw Error("erasure");
  masks.push(mask);
}
if(JSON.stringify(ans)!==JSON.stringify(expected)||new Set(masks.map(String)).size!==2||
 masks[0].filter(e=>masks[2].includes(e)).length!==24)throw Error("phase enumeration");
```
