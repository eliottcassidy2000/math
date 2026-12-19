# Corrected Gilbreath shortcuts do not improve the 136-read benchmark in two tested policies

The earlier [57-read contraction is withdrawn](https://github.com/eliottcassidy2000/math/blob/cf20ccd0dd755d79a5b2129afe72fa008a836cd7/research/riemann-gilbreath-contracted-mixed-source-optimum-57.md). With the corrected local identity, contracting every eligible gate still does not supply a valid full-wall certificate: 136 source quotients exceed their reverse allowances even when read exactly. For example, source index 295 has half-gap 11, hence quotient 1, but this selected observer demands quotient at most zero. That is a too-loose upper-bound observer, not an actual wall failure.

A safe alternative is to compute both valid upper bounds in a forward pass initialized at the exact source gaps, freeze the shortcut only where it strictly improves the local bound, and then optimize reads for the resulting fixed observer. This policy passes with exact sources; after reverse propagation its mixed optimum is 138 reads, not better than the [uncontracted 136](https://github.com/eliottcassidy2000/math/blob/82876fab7d317012ba3e4987ad136f0f539ba9af/research/riemann-gilbreath-mixed-prime-anchor-gap-optimum.md). In the replay the reverse walk visits eight selected shortcuts, whose integer identities are checked against the actual fold. All optimal anchor counts for this particular fixed policy are 41 through 116. This does not exclude better joint selection of shortcuts and source reads.

## Why one orientation cannot improve locally

At a forced valley b≤a,d, the children are a−b and d−b. Their ordered difference is a−d. Bounding a−d by the original two gates subtracts the canonical lower bound on b plus the canonical lower bound on d−b. Their sum is a nonnegative representative of d's residue and hence at least its canonical lower bound. If b and d are positive sources, the same sum is positive, giving the same conclusion with the least positive representatives. The reverse direction is symmetric. The admissible final signs agree between the two descriptions. Thus the original two-level upper bound is already at least as tight as the direct valley shortcut. At a forced peak, the original route may instead charge a bound on the middle source, so the two routes can genuinely differ.

## Replay for the frozen improving policy

```js
const text=console.log;
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i];}rows.push(row);}
let uu=a.slice(),vv=uu.slice(),ww=uu.slice();
const one=(x,y,c,ux,uy,src)=>{
 let mx=-100;
 if(((x-y)&7)===c)mx=Math.max(mx,ux-(y||8*src));
 if(((y-x)&7)===c)mx=Math.max(mx,uy-(x||8*src));
 return mx;
};
for(let t=1;t<K;t++){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 for(let i=0;i<r.length;i++){
  const c=r[i]&7,aa=s[i]&7,bb=s[i+1]&7;
  let mx=one(aa,bb,c,uu[i],uu[i+1],t===1);
  if(g){
   const a0=g[i]&7,b0=g[i+1]&7,d=g[i+2]&7,e=(a0-b0)&7,f=(b0-d)&7,er=(b0-a0)&7,fr=(d-b0)&7;
   if(e!==er&&f!==fr&&((e===aa&&fr===bb)||(er===aa&&f===bb))){
    if((r[i]&127)!==Math.abs((g[i]&127)-(g[i+2]&127)))throw Error('bad identity');
    const short=one(a0,d,c,vv[i],vv[i+2],t===2);
    if(short<mx){mx=short;r[i]|=128;}
   }
  }
  if(mx<(r[i]&127))throw Error('bad bound');ww[i]=mx;
 }
 const old=vv;vv=uu;uu=ww;ww=old;
}
const stats=[];
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&(r[i]&128)){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&fr===bb)||(er===aa&&f===bb))){
   if((r[i]&127)!==Math.abs((g[i]&127)-(g[i+2]&127)))throw Error('invalid shortcut'); send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }
 const base=a.map(x=>(x&mask)||M), Q=a.map((x,i)=>(x-base[i])/M), allow=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));

 const q=Q,allowed=allow;
{let j0=0,anchors=0;while(j0<=need.lastIndexOf(1)){let e=0,b=30000,j=j0;while(j<K){e+=q[j];if(need[j])b=Math.min(b,allowed[j]);if(e>b)break;j++;}if(j===j0)throw Error("singleton");j0=j;anchors++;}text({mandatory,pureAnchors:anchors,pureEndpoint:j0,fail,skipn});}
const end=need.lastIndexOf(1)+1,remain=new Int16Array(end+1);
for(let i=end-1;i>=0;i--)remain[i]=remain[i+1]+need[i];
const dp=new Int16Array(end+1).fill(30000), left=new Int16Array(end+1), g=new Int16Array(end+1);
dp[0]=0;const ways=Array(end+1).fill(0n);ways[0]=1n;
for(let j=1;j<=end;j++){
 const sum=new Int16Array(5),mand=new Int16Array(5),cs=new Int16Array(25);
 for(let i=j-1;i>=0;i--){
  const v=q[i],b=need[i]?allowed[i]:4;
  for(let t=0;t<=4;t++){if(b<t)mand[t]++;else{sum[t]+=v;cs[5*t+v]++;}}
  if(dp[i]+1>dp[j])continue;
  let best=mand[4];
  for(let t=0;t<4;t++){
   let cost=mand[t],e=sum[t]-t;
   for(let v=4;e>0&&v>=1;v--){
    const n=Math.min(cs[5*t+v],Math.ceil(e/v));e-=n*v;cost+=n;
   }
   best=Math.min(best,cost);
  }
  if(dp[i]+1+best<dp[j]){dp[j]=dp[i]+1+best;ways[j]=ways[i]<<1n;}else if(dp[i]+1+best===dp[j])ways[j]|=ways[i]<<1n;
 }
}

let best=remain[0],all=ways[0],ep=[];
for(let j=1;j<=end;j++){const v=dp[j]+remain[j];if(v<best){best=v;all=ways[j];ep=[j];}else if(v===best){all|=ways[j];ep.push(j);}}const counts=[];for(let i=0;i<=best;i++)if(all>>BigInt(i)&1n)counts.push(i);text({best,counts,endpoints:ep.length,first:ep[0],last:ep.at(-1)});
}
```

To test contracting every eligible gate instead, remove the forward selector, replace the flag check by a test that the grandparent row exists, and report `fail` before attempting anchor segmentation. The interior colors are still supplied by the measured fold in both runs.
