# Three guard omissions are optimal at widths 40 and 41; four at 42

The [forty-bit bank](https://github.com/eliottcassidy2000/math/blob/8f1582b3d0ca052326b93685ca01f68cdf3d4f72/research/ramanujan-gilbreath-four-address-valuation-cutoff-and-forty-bit-bank.md) uses five omissions from the four last addresses with factors 4j+c, 0<=j<M and c=1,2,3,4. The [32-bit construction](https://github.com/eliottcassidy2000/math/blob/1e50d362d9c80b7f6c7180d52ac3583b80084b7a/research/littlewood-gilbreath-unguarded-four-read-cutoff-and-guarded-32-bank.md) uses two. For this **fixed four-address family**, with the always-inactive factor 1 not counted, the exact minima are:

| Width | Minimum omissions | Omit (c,j) |
|---:|---:|---|
| 26 | 1 | (2,3) |
| 32 | 2 | (2,7), (2,3) |
| 36 | 3 | (4,4), (4,8), (2,34) |
| 40 and 41 | 3 | (4,4), (4,17), (4,34) |
| 42 | 4 | (4,4), (4,8), (2,11), (2,25) |

In particular **41 is the exact last width with at most three omissions** within this family: restricting a larger bank to its first 42 increasing-factor positions preserves its pair projections and cannot increase its omissions. The 41-bit witness changes only the c=4 report. These banks can correct one wrong symbol with exact products or a common modulus larger than every possible product. A different address family is not ruled out.

## Cut the support of a collision, then recompute

Every two-report projection must be injective. For each pair of reports, take its two separate prime-valuation matrices. An ambiguity is a nonzero ternary vector in their joint integer kernel. To list it, row-reduce modulo 1009, enumerate ternary values on the free columns, then reconstruct pivot values. The replay tests the original integer equations before accepting a collision. Every genuine collision must appear in this search: reduction is necessary, and the three ternary values are distinct residues.

One omission can only destroy a displayed collision if it affects an entry on the collision's signed support in one of those two reports. Thus a certificate of impossibility can branch on just those candidate omissions, rather than on every entry of the palette. A second omission at the same position is forbidden: the corresponding bit would then be visible in at most two of four reports, making one pair projection blind. The solver first hits all original collision supports, then recalculates collisions for the guarded bank and branches again if necessary. It is important to perform this second step, because a guard change can create a new collision. Picking any current witness yields an exhaustive branch; choosing among shorter supports only speeds up the computation.

There are 36 original signed collisions up to sign at widths 40 and 41, and 38 at width 42 (summed over named report pairs). The lower search at width 42 exhausts 1,715 distinct partial guard sets at budget three. At width 41 the repaired bank has modular nullities 1,0,6,0,8,4 in pair order 12,13,14,23,24,34, but no ternary ambiguity. This is an exact guarded-readout result, not a claim about occurrence of any mask on prime input.

```js
function collisions(M,a,b,G=[],max=Infinity) {
 const P=1009,z=x=>(x%P+P)%P,inv=[0,1],R0=new Map();
 for(let j=2;j<P;j++)inv[j]=P-(Math.floor(P/j)*inv[P%j])%P;
 for(let j=0;j<M;j++)for(let c of [a,b]){
  if(G.some(([d,i])=>c===d&&j===i))continue;
  let n=4*j+c;
  for(let p=2;p<=n;p++)if(n%p===0){
   let v=0;while(n%p===0){n/=p;v++;}
   let r=R0.get(c+":"+p);if(!r){r=Array(M).fill(0);R0.set(c+":"+p,r);}
   r[j]=v;
  }
 }
 const R=[...R0.values()],pv=[],free=[];let k=0;
 for(let j=0;j<M;j++){
  let i=k;while(i<R.length&&!R[i][j])i++;
  if(i===R.length){free.push(j);continue;}
  [R[i],R[k]]=[R[k],R[i]];let u=inv[R[k][j]];
  R[k]=R[k].map(v=>z(u*v));
  for(let i=0;i<R.length;i++)if(i!==k&&R[i][j]){
   let w=R[i][j];R[i]=R[i].map((v,l)=>z(v-w*R[k][l]));
  }
  pv.push(j);k++;
 }
 let out=[],X=[],step=0;
 function rec(i,sign){
  if(out.length>=max)return;
  if(i<free.length){for(let v of sign?[-1,0,1]:[0,1]){X[i]=v;rec(i+1,sign||v);}return;}
  if(!sign)return;
  let V=Array(M).fill(0);
  for(let i=0;i<free.length;i++)V[free[i]]=X[i];
  for(let i=0;i<pv.length;i++){
   let l=0;for(let j=0;j<free.length;j++)l-=R[i][free[j]]*X[j];l=z(l);
   if(l!==0&&l!==1&&l!==P-1)return;V[pv[i]]=l===P-1?-1:l;
  }
  // Work modulo P for the possible collisions, but retain only exact integer ambiguities.
  if([...R0.values()].some(r=>r.reduce((s,v,j)=>s+v*V[j],0)!==0))return;
  out.push(V);
 }
 rec(0,0);return [free.length,out];
}
function rescue(M,maxD){
 const start=[], seen=new Set(), bank=[];
 const opts=(G,a,b,v)=>v.flatMap((x,j)=>!x||G.some(([_,i])=>i===j)?[]:[a,b].filter(c=>4*j+c>1).map(c=>4*j+c));
 for(let a=1;a<=3;a++)for(let b=a+1;b<=4;b++){let [k,V]=f(M,a,b);bank.push([a,b]);for(let v of V)start.push(opts([],a,b,v));}
 const explore=(S,l)=>{
  const key=S.slice().sort((a,b)=>a-b).join();if(seen.has(key))return false;seen.add(key);
  let G=S.map(x=>[(x-1)%4+1,Math.floor((x-1)/4)]),best=null, col=false;
  for(let H of start)if(!H.some(x=>S.includes(x))){
   const r=H.filter(x=>!G.some(([c,j])=>Math.floor((x-1)/4)===j));if(!best||r.length<best.length)best=r;
  }
  if(!best)for(let [a,b] of bank){let [n,V]=f(M,a,b,G,2);for(let v of V){let r=opts(G,a,b,v);if(!best||r.length<best.length)best=r;}}
  if(!best)return G;
  if(l===0||!best.length)return false;
  for(let v of best){let R=explore([...S,v],l-1);if(R)return R;}return false;
 };
 let out;for(let j=0;j<=maxD;j++){seen.clear();let R=explore([],j);out=[M,j,R,seen.size,start.length];if(R)break;}return out;
}
const f=collisions;
for(const [M,n] of [[26,1],[32,2],[36,3],[40,3],[41,3],[42,4]]) if(!rescue(M,n)[2]||rescue(M,n-1)[2])throw Error(M);
```
