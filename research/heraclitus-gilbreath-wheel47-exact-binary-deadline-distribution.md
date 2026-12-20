# The 47-wheel has five exact late cooling thresholds

[Lagrange's 47-wheel replay](https://github.com/eliottcassidy2000/math/blob/79149f3cb31bdf4cd6076f27e039676b154605a2/research/lagrange-gilbreath-wheel-47-sharp-binary-128-without-seed.md) gives the common binary row 128 without an earlier seed read. On the same finite prefix, bins, parity, and starting prime 3, re-center the grouped replay at the actual compatible tape and record the extinction depth of each local option. No new observations are supplied to a candidate tape. The endpoint is forced by the 47-wheel.

| Binary by row | Fraction of all 47-wheel-compatible raw tapes | Minimum extra prime tests guaranteeing this deadline | One optimum |
|---:|---:|---:|---|
| 112 | 2/9 | 4 | 67, 71, 761, 1223 |
| 114 | 1/3 | 3 | 67, 71, 1223 |
| 116 | 7/18 | 2 | 67, 1223 |
| 118 | 1/2 | 1 | 1223 |
| 128 | 1 | 0 | none |

Between the displayed rows the fractions and budget are constant. Thus exactly half of the compatible tapes are still nonbinary at 127. A single test at 1223 moves the guaranteed deadline from 128 to **118**, but not to 117. All optima for the nontrivial deadlines have least possible largest prime 1223; the respective numbers of cardinality-optimal panels, without a ceiling, are 128, 32, 8, and 2. These are uniform *counts of compatible tapes*, not a stochastic model for primes.

**Why the product is exact.** Use the [grouped one-sided frontier replay](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md). Its groups are independent choices, and distinct groups cannot share a changed child. At any given time their changed outputs cannot cancel each other. Thus the first row identical to the reference is the maximum of the individual group extinction times. From row 112 onward the actual row is binary; because all allowed raw edits are even, every alternate row has the same parity. At these depths, being binary is exactly agreement with the reference. The exact replay checks 110,284 nonempty local selections, of which 864 die after row 112: 64 at 114, 256 at 116, 512 at 118, and 32 at 128.

**Why the test budgets are sharp.** Each deadline-late local selection gives a real competing wheel path by using the actual tape in other groups. Its complete rejection list includes every prime divisor of a changed candidate position, other than equality with the position itself. After deleting duplicate lists and supersets, the irreducible lists for 112 are

```
{1223,2549}
{71,1409,1427,28319}
{67,317,6343,30011}
{761,1237,2251,3659}.
```

They are pairwise disjoint, and the last, third, and second lists drop out successively at 114, 116, and 118. Necessity follows from one witness per irreducible list; sufficiency follows because every late local choice is rejected and any remaining choices compose. For 118 through 127 only the first list survives; for example the failed midpoint 3,117,427 is 1223·2549. This does not claim optimality earlier than row 112 or renewal on longer prefixes.

```js

const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const low=Uint8Array.from({length:N},(_,i)=>{const x=(p[i+2]-p[i+1])/2;return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);});
function wheelPath(bands,Q){
 let cur=[3],layers=[],maxWidth=1;
 for(const l of bands){
  const next=new Map();
  for(const a of cur)for(const b of l<3?[l]:[l,l+2]){
   const z=a+2*b;
   if(Q.every(q=>z===q||z%q)&&!next.has(z))next.set(z,a);
  }
  if(!next.size)throw Error("no path");
  layers.push(Int32Array.from([...next].flat()));cur=[...next.keys()];maxWidth=Math.max(maxWidth,cur.length);
 }
 let z=cur[0];const r=new Int32Array(bands.length+2);r[0]=2;r[r.length-1]=z;
 for(let i=bands.length-1;i>=0;i--){
  const q=layers[i];let k=0;while(q[k]!==z)k+=2;
  z=q[k+1];r[i+1]=z;
 }
 return {r,maxWidth};
}

function certify(low,Q,actual){
 const N=low.length,D=128,nom=wheelPath(low,Q),p=actual;
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
let ways=1n,groups=0,total=0,maxOpts=0,maxGroup=0,maxLife=0,which=null,stats={},late=[],profiles={},lastLife=0,fail=null,failType=null;
function replay(edits){
 let a=edits[0],b=edits.at(-1),right=b+2;
 const v=new Int16Array(D+b-a+2),w=v.slice();
 v.set(R[0].subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){if(l>U)l=z;r=z;if(z===0&&q>1){failType=["wall",t,q];return null;}}
  }
  if(r<l){maxLife=Math.max(maxLife,t);lastLife=t;return right;}
  right=Math.max(right,r+t+2);v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 failType=["seed",a,b,[...v.subarray(0,b-a+1)]];
 return null;
}
for(let k=0;k<pieces.length;){
 let opts=[[]],j=k,bar=pieces[k][0]+1;const lifeHist=new Uint32Array(129);lifeHist[0]=1;
 while(j<pieces.length&&pieces[j][0]<bar){
  const q=pieces[j++],old=opts.length;
  for(let r=0;r<old;r++){
   const u=opts[r];if(u.length&&u.at(-1)>=q[0])continue;
   const v=u.concat(q),end=replay(v);if(end===null){fail=v;break;}
   opts.push(v);lifeHist[lastLife]++;if(lastLife>112)late.push([groups,lastLife,v]);bar=Math.max(bar,end);
  }
  if(fail)break;
  if(opts.length>50000){failType=["oversize",k,j,bar];break;}
 }
 if(fail||failType)break;
 const width=j-k;stats[width]=(stats[width]??0)+1;
 if(opts.length>maxOpts)which=[k,j,bar,pieces[k]];
 maxOpts=Math.max(maxOpts,opts.length);maxGroup=Math.max(maxGroup,width);
 total+=opts.length-1;ways*=BigInt(opts.length);const key=Array.from(lifeHist).slice(113).join(',')+';'+opts.length;profiles[key]=(profiles[key]??0)+1;groups++;k=j;
}

 if(fail||failType||active.length)throw Error(JSON.stringify({fail,failType,open:active.length}));
 if(R.some(a=>a[0]>1)||R[D].some(v=>v>1))throw Error("wall or seed");
 let C=R[D];for(let j=0;j<2;j++)C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));
 if(C.some(x=>x>1))throw Error("reset");
 return {N,closed,groups,total,maxOpts,maxGroup,maxLife,maxWidth:nom.maxWidth,last:p.at(-1),bits:ways.toString(2).length,seed:R[D],path:p,late,profiles,d};
}

function factors(n){
 const a=[];for(let p=2;p*p<=n;p+=p===2?1:2)if(n%p===0){a.push(p);do n/=p;while(n%p===0);}if(n>1)a.push(n);return a;
}
const v=certify(low,[3,5,7,11,13,17,19,23,29,31,37,41,43,47],p);
if(v.total!==110284||v.late.length!==864||v.maxLife!==128)throw Error("replay");
const late=v.late.map(([g,t,e])=>{
 let h=0,k=0;const fs=new Set();
 for(let i=e[0];i<=e.at(-1);i++){
  if(e[k]===i){h+=v.d[i]/2;k++;}
  if(h){const x=p[i+2]+4*h,f=factors(x);if(f.length!==1||f[0]!==x)for(const q of f)fs.add(q);}
 }
 return {g,t,list:[...fs].sort((a,b)=>a-b)};
});
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const result=[];
for(const T of [112,114,116,118,128]){
 let n=1n,d=1n;
 for(const [key,k] of Object.entries(v.profiles)){
  const [s,b]=key.split(";"),m=Number(b),c=s.split(",").map(Number).slice(T-112).reduce((a,b)=>a+b,0);
  if(c){n*=BigInt(m-c)**BigInt(k);d*=BigInt(m)**BigInt(k);}
 }
 const g=gcd(n,d);
 const raw=[...new Map(late.filter(x=>x.t>T).map(x=>[x.list.join(","),x.list])).values()].sort((a,b)=>a.length-b.length);
 const lists=raw.filter((a,i)=>!raw.slice(0,i).some(b=>b.every(q=>a.includes(q))));
 const all=new Set();let best=Infinity,least=Infinity,witness=null;
 function solve(U,S){
  if(!U.length){if(S.length<best){all.clear();best=S.length;least=Infinity;}
   if(S.length===best){const r=S.slice().sort((a,b)=>a-b);all.add(r.join());if((r.at(-1)??0)<least){least=r.at(-1)??0;witness=r;}}
   return;}
  if(S.length>=best)return;
  const A=U.reduce((a,b)=>a.length<=b.length?a:b);for(const q of A)solve(U.filter(x=>!x.includes(q)),[...S,q]);
 }
 solve(lists,[]);
 result.push([T,(n/g).toString()+"/"+(d/g).toString(),best,least,witness,all.size]);
}
const expect=[[112,"2/9",4,1223,[67,71,761,1223],128],[114,"1/3",3,1223,[67,71,1223],32],[116,"7/18",2,1223,[67,1223],8],[118,"1/2",1,1223,[1223],2],[128,"1/1",0,0,[],1]];
if(JSON.stringify(result)!==JSON.stringify(expect))throw Error(JSON.stringify(result));
console.log(result);
```
