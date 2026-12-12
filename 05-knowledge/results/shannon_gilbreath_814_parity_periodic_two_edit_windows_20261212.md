# Two physical deletions do not make a long 128-periodic parity track

December 12, 2026. Within the **54 named maximum 814-site descendants** of the 819-site 191# parent in [Littlewood's wheel census](https://github.com/eliottcassidy2000/math/commit/051cb15167610892430e145f6c84b63630a38e75), this extends the [zero-edit site-parity observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797087696424229). This is not a census over all wheel phases or a claim about actual primes.

For retained even offsets \(x_i\), set \(b_i=x_i/2\bmod2\). Strict site periodicity means \(b_{i+128}=b_i\). Gap parity periodicity means the parity of the halved gaps repeats at lag 128. Equivalently, \(b_{i+128}\oplus b_i\) is constant, either zero or one. These tests differ in the optimum after two additional edits.

| Allowed additional site deletions | Longest strict site window | Longest gap-periodic window (sites) |
|---:|---:|---:|
| 0 | 137 | 137 |
| 1 | 140 | 140 |
| 2 | 143 | 144 |

All windows retain cap 18. For the strict two-edit record, start from the descendant whose parent holes are \(\{1490,1808,2372,3698,1566\}\), delete 1560 and 1596, and take endpoints 1478 and 2730. For the gap-only record, take parent holes \(\{1490,1808,5052,3698,4016\}\), delete 5138 and 5192, and take endpoints 3950 and 5238. Its comparison bit is one. The strict two-edit histogram over the 54 parents is \(141:18,\ 142:18,\ 143:18\); the gap-periodic histogram is \(141:4,\ 142:26,\ 143:20,\ 144:4\).

## Exact edit transfer

Free endpoints mean one need only delete marks strictly inside the final window, leaving the rest of the parent untouched. An edit that works in the window does not break the cap elsewhere. Nonadjacent deletions are legal precisely when each corresponding merged gap is legal, and adjacent deletions are legal when the sum of their three gaps is at most 18. It is thus exhaustive to check legal masks on the whole parent.

If \(k\le2\) marks were removed, let \(s(i)\) count the deletion boundaries at or before edited index \(i\); the corresponding original index is \(i+s(i)\). The edited comparison is \(b_{i+s(i)}\oplus b_{i+128+s(i+128)}\). Its formula changes only at the deletion boundaries and their translates by \(-128\). There are at most five pieces, each a slice of one of the three original comparisons at lags 128–130. A range summary recording the first and last bit, the boundary-run lengths, and the best interior run combines these pieces exactly. Strict site parity only counts zero runs, but the boundary bits are retained in both modes. A comparison run of length \(q\) gives \(128+q\) sites, and conversely.

The replay checks 6,775,311 legal nontrivial edit masks for each test, with a deterministic subsample independently scanned on the edited row. These edited subsets remain admissible. They can also be realized as exact finite wheels at some (possibly much larger) cutoff: preserve phases clearing other offsets, use separate primes larger than the span to remove desired offsets individually, and choose a safe phase at every intervening prime. That does not make the retained offsets simultaneously prime.

## Complete replay

```js
const b=7516913562279085376486218809473933880994312112488724970781985075394268931603874911n;
const p=[];for(let n=2;n<=191;n++)if(p.every(q=>n%q))p.push(n);
const A=Array.from({length:6909},(_,x)=>x).filter(x=>p.every(q=>(Number(b%BigInt(q))+x)%q));
const D=[1566,3906,4008,4016,4712,5192,5702,5858];
const parents=[];
for(const c of [2372,5052,5412])for(const q of [3698,6536]){
 for(const d of D)parents.push([1490,1808,c,q,d]);
 parents.push([1490,1518,c,q,3906]);
}
const gcd=(x,y)=>y?gcd(y,x%y):x;
function build(X,L,strict){
 const bit=X.map(x=>(x/2)&1),N=X.length;
 const logs=Array.from({length:N+1},(_,i)=>i?31-Math.clz32(i):0);
 const Q=Array.from({length:3},(_,j)=>{const g=L+j,a=bit.slice(g).map((v,i)=>v^bit[i]),n=a.length;
  const l=new Int16Array(n),r=new Int16Array(n);
  for(let i=0;i<n;i++)l[i]=1+(i&&a[i]===a[i-1]?l[i-1]:0);
  for(let i=n-1;i>=0;i--)r[i]=1+(i+1<n&&a[i]===a[i+1]?r[i+1]:0);
  const S=[strict?r.map((n,i)=>a[i]===0?n:0):r];for(let w=2,p=1;w<=n;w*=2,p++){
   const s=new Int16Array(n-w+1),p0=S[p-1]; for(let i=0;i<s.length;i++)s[i]=Math.max(p0[i],p0[i+w/2]);S.push(s);
  }return {a,l,r,S};});
 function scan(d,e,k){
  if(k<2)e=N*2;
  if(!k)d=N*2;
  const end=N-L-k;
  let best=0,tail=0,last=-1, i=0;
  while(i<end){
   const v=+(i>=d)+ +(i>=e),u=+(i+L>=d)+ +(i+L>=e);
   let j=end;
   if(i<d&&d<j)j=d;if(i<e&&e<j)j=e;
   if(i<d-L&&d-L<j)j=d-L;if(i<e-L&&e-L<j)j=e-L;
   const q=Q[u-v],s=i+v,t=j+v,len=j-i,b0=q.a[s],b1=q.a[t-1];
   const pref=Math.min(len,q.r[s]),suff=Math.min(len,q.l[t-1]); let max=Math.max(!strict||b0===0?pref:0,!strict||b1===0?suff:0);
   const lo=s+pref,hi=t-suff;
   if(hi>lo){const w=logs[hi-lo],R=q.S[w];max=Math.max(max,R[lo],R[hi-(1<<w)]);}
   best=Math.max(best,max,last===b0&&(!strict||b0===0)?tail+pref:0);
   tail=(pref===len&&last===b0)?tail+len:suff;last=b1;i=j;
  }
  return L+best;
 }
 return scan;
}
function direct(X,L,ii=[],strict=false){
 const Y=X.filter((_,j)=>!ii.includes(j)).map(x=>(x/2)&1);let v=-1,n=0,best=0,start=0,where=0;
 for(let i=0;i+L<Y.length;i++){const x=Y[i]^Y[i+L];if(x!==v){v=x;n=0;start=i;}n++;if((!strict||x===0)&&n>best){best=n;where=start;}}
 return [L+best,where];
}
function replay(strict){
const hist=[{}, {}, {}], glob=[0,0,0],witness=[null,null,null];let scans=0;
for(const [i0,D] of parents.entries()){
 const X=A.filter(x=>!D.includes(x)),N=X.length,L=128;
 if(N!==814||X.some((x,i)=>i&&x-X[i-1]>18))throw Error('parent');
 const scan=build(X,L,strict),ok=X.map((x,i)=>i>0&&i<N-1&&X[i+1]-X[i-1]<=18);
 const local=[scan(0,0,0),0,0], jj=[[],[],[]];
 if(local[0]!==direct(X,L,[],strict)[0])throw Error('baseline');
 for(let d=1;d<N-1;d++)if(ok[d]){
  const z=scan(d,0,1);scans++;if(z>local[1]){local[1]=z;jj[1]=[d];}
  for(let e=d+1;e<N-1;e++)if(ok[e]&&(e>d+1||X[e+1]-X[d-1]<=18)){
   const v=scan(d,e-1,2);scans++;if(v>local[2]){local[2]=v;jj[2]=[d,e];}
   if((d*17+e)%1237===i0 && v!==direct(X,L,[d,e],strict)[0])throw Error('mismatch');
  }
 }
 for(let k=0;k<=2;k++){
  hist[k][local[k]]=(hist[k][local[k]]||0)+1;
  if(local[k]>glob[k]){
   glob[k]=local[k];
   const [v,s]=direct(X,L,jj[k],strict);if(v!==local[k])throw Error('record');
   const Y=X.filter((_,j)=>!jj[k].includes(j));
   witness[k]={D,removed:jj[k].map(i=>X[i]),ends:[Y[s],Y[s+v-1]]};
  }
 }
}
return {scans,hist,glob,witness};
}
for(const [strict,expected] of [[true,[137,140,143]],[false,[137,140,144]]]){
 const r=replay(strict);if(String(r.glob)!==String(expected)||r.scans!==6775311)throw Error('census');console.log({strict,...r});
}
```
