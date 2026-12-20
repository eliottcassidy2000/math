# The marked 120→240 repair has a sharp 19-prime Brier construction

The [single-binary-refinement construction](https://github.com/eliottcassidy2000/math/blob/f83cfebb29bf914e5f11570fe283b7680be0afee/research/shannon-brier240-single-binary-refinement.md) used 15 old guards and five of the six new guards. [Euler classified its 24 minimal new-prime repairs](https://github.com/eliottcassidy2000/math/blob/286061154859b816a896262c124a9a04c017d9bc/research/euler-brier240-minimal-repair-factorization.md). But minimizing added guards is not the same as minimizing *all* guards once the repair is installed.

**All 24 of those completed 20-guard templates have precisely one redundant old prime: 61681.** Every other guard has a singleton-covered signed phase, so must remain in any sub-bank of that completed assignment. Deleting 61681 gives 24 distinct 19-prime Brier progressions.

This is also the global minimum over the following fixed-base family: hold the old prime phases fixed when used, permit arbitrary deletion of old guards, and permit arbitrary phase assignments of the six available new primes. The minimum is 19 and there are exactly 24 assignments attaining it.

## Proof of the global fixed-family minimum

The twelve old holes force at least five new guards by the previous proof. If five are used, there are only the 24 classified repair assignments, and each has 19 mandatory old/new guards. If all six new guards are used, a bank of size ≤19 would have to omit at least two old guards.

For each of the 105 pairs of omitted old primes, collect the entire set H of signed cells not covered by the remaining fixed old rows. For any new prime the largest possible contribution to H is the maximum intersection of H with one of its phase masks. The sum of these six maxima upper bounds coverage of H. That bound alone excludes 103 pairs. The two remaining candidate omissions are:
```
old omitted             required cells   sum of capacities
241,61681                     24                24
61681,4562284561              18                19
```
In both cases exact six-guard cover recursion fails. Pick an uncovered cell with the fewest available guard/phase options, then branch on choosing one such guard and remove it from the unused bank; this is exhaustive since that cell must be hit. The two exact exclusions take 210 recursive calls in total. Hence six new guards cannot produce a 19-guard configuration, much less an 18-guard one. For a separate direct 18-guard lower check, all 455 triples of old omissions fail even the crude capacity bound; the closest is {241,61681,4562284561}, needing 26 with capacity 24.

## Smallest representative in these 24 reduced progressions

The exact CRT scan, taking the least positive odd solution with the 19 required primes, gives
```
k = 6131565707098805362112548274034784407100793319781766953
M = 81420286716504233181663290937363683460661484001683589570
```
The positive representatives of k modulo M are Brier numbers. The minimum here is over these 24 fixed-family progressions only, not a globally smallest Brier number.

Its new rows (prime, order, minus phase, plus phase) are
```
257         16      7     15
97          48     47     23
673         48     15     39
394783681  240    198     78
4278255361  80     78     38
```
All 15 original rows except 61681 are unchanged. The order-240 prime 46908728641 is not used. The CRT coefficient exceeds every selected guard, so each divisor is proper.

## Replay

The first routine checks the 24 repairs, tests all 480 signed phases, extracts singleton-covered guards, and computes the exact CRT representatives. The second tests all 105 possible old-guard deletion pairs with all six new guards available.

```js
const R=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const N=240,news=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],pool=news.slice(3),holes=[78,198];
const mod=(x,p)=>(x%p+p)%p;
function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return (u%m+m)%m;}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r;}
function crt(rows,mask){let k=1n,M=2n;for(let i=0;i<rows.length;i++)if(mask>>i&1){const [pp,d,r,s]=rows[i],p=BigInt(pp),x=r!==null?inv(pow(2n,BigInt(r),p),p):p-inv(pow(2n,BigInt(s),p),p);let h=modBig((x-k)*inv(M%p,p),p);k+=M*h;M*=p;}return [String(k),String(M)];}
const modBig=(x,p)=>(x%p+p)%p,pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function scan(rows){
 let C=[[],[]],hits=[],loss=Array(rows.length).fill(0);
 for(let s=0;s<2;s++)for(let e=0;e<N;e++){let m=0;for(let i=0;i<rows.length;i++)if(rows[i][2+s]!==null&&e%rows[i][1]===rows[i][2+s])m|=1<<i;if(!m)throw Error("hole");C[s][e]=pop(m);hits.push(m);if((m&(m-1))===0)loss[Math.log2(m)]++;}
 const clauses=[...new Set(hits)].filter(m=>!hits.some(z=>z!==m&&(m&z)===z));let mandatory=clauses.filter(m=>pop(m)===1).reduce((a,b)=>a|b,0),best=rows.length,sets=[];
 function go(m){if(pop(m)>best)return;let missing=clauses.filter(z=>!(z&m));if(!missing.length){let c=pop(m);if(c<best){best=c;sets=[];}if(!sets.includes(m))sets.push(m);return;}let z=missing.reduce((a,b)=>pop(a)<pop(b)?a:b);for(let i=0;i<rows.length;i++)if(z>>i&1)go(m|(1<<i));}
 go(mandatory);
 let keys=sets.map(m=>({mask:m,primes:rows.filter((_,i)=>m>>i&1).map(x=>x[0]),crt:crt(rows,m)}));
 return {rows,loss,mandatory:rows.filter((_,i)=>mandatory>>i&1).map(x=>x[0]),best,keys,J:C[0].filter((x,e)=>x>=2&&C[1][e]>=2).length,S:C[0].filter(x=>x>=2).length+C[1].filter(x=>x>=2).length,worst:Math.max(...loss),crt:crt(rows,(1<<rows.length)-1)};
}
let result=[];
for(const r16 of [7,15])for(const flip of [0,1]){
 const p48=r16===7?[15,47]:[23,39];if(flip)p48.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  let rows=A.concat([[257,16,r16,(r16+8)%16],[97,48,p48[0],(p48[0]+24)%48],[673,48,p48[1],(p48[1]+24)%48]]);
  for(const [k,h] of [[i,78],[j,198]]){let [p,d]=pool[k],r=mod(h-d/2,d);rows.push([p,d,r,(r+d/2)%d]);}
  result.push(scan(rows));
 }
}
return result;})();
if(R.length!==24||R.some(z=>z.best!==19||z.mandatory.length!==19||
 z.rows.filter(r=>!z.mandatory.includes(r[0])).map(r=>r[0]).join()!=="61681"))throw Error("mandatory");
const min=R.flatMap(z=>z.keys).reduce((a,b)=>BigInt(a.crt[0])<BigInt(b.crt[0])?a:b);
if(min.crt[0]!=="6131565707098805362112548274034784407100793319781766953"||
 min.crt[1]!=="81420286716504233181663290937363683460661484001683589570")throw Error("minimum");
const S=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],N=240,full=(1n<<480n)-1n;
function mask(d,r,s){let z=0n;for(let e=0;e<N;e++){if(r!==null&&e%d===r)z|=1n<<BigInt(e);if(s!==null&&e%d===s)z|=1n<<BigInt(N+e);}return z;}
const old=A.map(x=>mask(x[1],x[2],x[3])),bank=B.map(([p,d])=>Array.from({length:d},(_,r)=>mask(d,r,(r+d/2)%d))),pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
let results=[],bound=0,calls=0,feasible=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const H=full^old.reduce((s,x,t)=>t===i||t===j?s:s|x,0n),target=pc(H),opts=bank.map(X=>[...new Set(X.map(m=>m&H))]),cap=opts.reduce((s,X)=>s+Math.max(...X.map(pc)),0);
 if(cap<target){bound++;continue;}
 const Q=opts.map(X=>X.filter(x=>!X.some(y=>x!==y&&(x&y)===x))),memo=new Set;
 function solve(m,unused){
  calls++;if(m===H)return true;if(!unused)return false;
  const key=[m,unused].join();if(memo.has(key))return false;
  let us=H&~m,cap=0;for(let p=0;p<6;p++)if(unused>>p&1)cap+=Math.max(...Q[p].map(x=>pc(x&us)));
  if(cap<pc(us)){memo.add(key);return false;}
  let best=null;for(let w=us;w;w&=w-1n){let bit=w&-w,options=[];for(let p=0;p<6;p++)if(unused>>p&1)for(const x of Q[p])if(x&bit)options.push([p,x]);if(best===null||options.length<best.length)best=options;if(!best.length)break;}
  for(const [p,x] of best)if(solve(m|x,unused^(1<<p)))return true;memo.add(key);return false;
 }
 const ok=solve(0n,63);results.push({p:[A[i][0],A[j][0]],target,cap,ok});if(ok)feasible.push(results.at(-1));
}
return {bound,remaining:results,calls,feasible};
})();
if(S.bound!==103||S.remaining.length!==2||S.feasible.length||S.calls!==210)throw Error("pair exclusion");
```

This transfers the marked guard-ownership idea from the [Riesel CRT rectangularization](https://github.com/eliottcassidy2000/math/blob/a0fb4d148a15505e5493f8735ef5792247a71caf/research/riesel-24-crt-rectangularizations-torus-slicing.md), the whole-prime-erasure factor constraint from Gilbreath, and the same-board versus marginal-count distinction from the reciprocal incidence calculation. A refinement may make an old guard redundant throughout the entire signed board, not just repair the named holes. Its old prime label 61681 is recoverable as exactly that redundant guard in every minimal repair. No assertion is made about arbitrary period-240 base phases or larger banks with more primes.
