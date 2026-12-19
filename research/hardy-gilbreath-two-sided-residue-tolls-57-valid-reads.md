# Two-sided residue tolls: a valid 57-read Gilbreath certificate on the measured panel

On the 8,192 half-gaps from prime 3, source cap 36 and the measured mod-8 fold colors are given. The exact minimum for the **source-interval and directed-allowance model specified here** is 57 reads: one optimal split is 15 prime anchors and 42 individual half-gaps. This is a new calculation, not a reinstatement of the withdrawn opposite/equal-sign shortcut. The code uses no two-row cancellations or skips. It uses no unmeasured-color conjecture.

| Number of shallow rows tightened | Paired sweeps performed | Mixed minimum | Anchors | Gaps |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 34 (converged) | 69 | 21 | 48 |
| 64 | 35 (cutoff) | 59 | 17 | 42 |
| 256 | 35 (cutoff) | 57 | 15 | 42 |

## Why the allowance changes

Use the [two-sided color sweeps](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md), with color-zero source gaps positive before the first sweep, as in [Gauss's 73-read refinement](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md). Both earlier computations price the tightened source intervals. Here the interval bounds also change the **reverse pass**:

1. For demand z≤b at z=|x−y|, skip the demand if the independent domain already has U_z≤b.
2. If x−y is a color-compatible sign, it can be excluded when U_x−L_y is below the least nonnegative representative of z. Otherwise demand x≤b+L_y. For the other sign demand y≤b+L_x.
3. At a shared node keep the least incoming demand. All dependencies go down one row, so induction proves the sufficiency of the terminal demands for every wall cell. The deeper part uses only ordinary color lower bounds where no tightened interval is stored.

The new ingredient is that a raised sibling floor increases the allowed magnitude **upstream**, not merely the fraction of an anchor block already accounted for. A separate forward pass verifies the entire wall starting from the maximum allowed source in each tightened interval. Thus the counted source reads guarantee the wall for every completion in the relaxation, not just the exact sample. No wall cap is used as an assumption when deriving the independent shallow intervals. Exactness of the count is only relative to the final componentwise allowances: apply the [anchor block dynamic program](https://github.com/eliottcassidy2000/math/blob/2c90a63b56c188f23a574cbd5e2ae555588fe1ef/research/hardy-gilbreath-hybrid-anchor-gap-certificate.md) to tightened source intervals. The 256-row result does not claim convergence, unrestricted optimality, or a way to get the color table without measuring it.

## Replay

The source and interval routines below are adapted from the linked two-sided pass. The exact integer fold builds the color input; the independent forward certificate pass takes only the colors and the interval/allowance bounds built by this replay.

```js
console.log((() => {
function raw(K=8192){
const sv=new Uint8Array(85000),p=[];for(let n=2;p.length<K+2;n++)if(!sv[n]){p.push(n);for(let j=n*n;j<sv.length;j+=n)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),c=[Uint8Array.from(a,x=>x&7)],b=a.slice();
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){b[i]=Math.abs(b[i]-b[i+1]);row[i]=b[i]&7;}c.push(row);}
const inf=30000,A=new Int16Array(K).fill(inf);
for(let t=K-1;t>=1;t--){
 const r=c[t],s=c[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));let prev=inf;
 for(let i=0;i<r.length;i++){
  const z=A[i],l=s[i],u=s[i+1],v=r[i];
  A[i]=Math.min(prev,((l-u)&7)===v?z+(v+u-l)/8:inf);
  prev=((u-l)&7)===v?z+(v+l-u)/8:inf;
 }
 A[r.length]=prev;
}
return {c,a,A};
}
function tighten(C,depth,passes){
 const U=C.slice(0,depth+1).map(row=>Int16Array.from(row,c=>36-((36-c)&7))),
       L=C.slice(0,depth+1).map(row=>Int16Array.from(row));
 for(let i=0;i<L[0].length;i++)if(!L[0][i])L[0][i]=8;
 function sweep(t){
 const A=L[t-1],B=U[t-1],D=L[t],E=U[t],x=C[t-1],y=C[t];let n=0;
 for(let i=0;i<y.length;i++){
  const j=i+1,c=y[i],a=A[i],b=B[i],u=A[j],v=B[j],d=D[i],e=E[i];
  const plus=((x[i]-x[j])&7)===c&&Math.max(d,a-v)<=Math.min(e,b-u),
      minus=((x[j]-x[i])&7)===c&&Math.max(d,u-b)<=Math.min(e,v-a);
  if(!plus&&!minus)throw Error("empty gate");
  let lo,hi;
  lo=Math.max(a,Math.min(plus?u+d:99,minus?u-e:99));hi=Math.min(b,Math.max(plus?v+e:-99,minus?v-d:-99));
  if(lo!==a||hi!==b){A[i]=lo;B[i]=hi;n++;}
  lo=Math.max(u,Math.min(plus?a-e:99,minus?a+d:99));hi=Math.min(v,Math.max(plus?b-d:-99,minus?b+e:-99));
  if(lo!==u||hi!==v){A[j]=lo;B[j]=hi;n++;}
  lo=Math.max(d,Math.min(plus?a-v:99,minus?u-b:99));hi=Math.min(e,Math.max(plus?b-u:-99,minus?v-a:-99));
  if(lo!==d||hi!==e){D[i]=lo;E[i]=hi;n++;}
 }return n;
 }
 let changes=[];
 for(let k=0;k<passes;k++){let n=0;for(let t=1;t<=depth;t++)n+=sweep(t);for(let t=depth;t>=1;t--)n+=sweep(t);changes.push(n);if(!n)break;}
 return {U,L,changes};
}
function mixed(a,A,L,U,variant=false){
const q=Int8Array.from(a,(x,i)=>(x-L[i])/8),B=Int16Array.from(a,(x,i)=>A[i]-(L[i]>>3));
const req=Uint8Array.from(a,(x,i)=>Number((U[i]>>3)>A[i]));
const n=req.lastIndexOf(1)+1,M=variant?a.length:n;
const dp=new Int16Array(M+1).fill(30000),back=new Int32Array(M+1);dp[0]=0;
let answer=30000,end=-1;
const cumulative=new Int16Array(M+1);for(let i=M-1;i>=0;i--)cumulative[i]=cumulative[i+1]+req[i];
for(let i=0;i<=M;i++){
 if(dp[i]+cumulative[i]<answer){answer=dp[i]+cumulative[i];end=i;}
 if(i===M)break;
 const cnt=new Int32Array(5),forced=new Int32Array(4),sum=new Int32Array(4),left=new Int32Array(20);
 let total=0,all=0;
 for(let j=i;j<M;j++){
  const x=q[j],b=B[j],need=req[j];total+=x;cnt[x]++;all+=need;
  for(let h=0;h<4;h++){
   if(need&&b<h){forced[h]++;sum[h]+=x;left[5*h+x]++;}
  }
  let best=all;
  for(let h=0;h<4;h++){
   let load=total-sum[h]-h,reads=forced[h];
   for(let x=4;x&&load>0;x--){
    const take=Math.min(cnt[x]-left[5*h+x],Math.ceil(load/x));load-=take*x;reads+=take;
   }
   if(load<=0&&reads<best)best=reads;
  }
  if(dp[i]+best+1<dp[j+1]){dp[j+1]=dp[i]+best+1;back[j+1]=i;}
 }
}
let cuts=[end];while(cuts[0]>0)cuts.unshift(back[cuts[0]]);
return {answer,end,anchors:cuts.length-1,gaps:answer-(cuts.length-1),n,last:cuts.slice(-10)};
}
const {c,a}=raw();
const out=[];
for(const dep of [16,64,256]){
 const {U,L,changes}=tighten(c,dep,35);
 let A=new Int16Array(a.length).fill(30000),B=A.slice();
 for(let t=a.length-1;t>=1;t--){
  const r=c[t],s=c[t-1],ll=L[t-1],uu=U[t-1];
  A[0]=Math.min(A[0],1);
  for(let i=0;i<r.length;i++){
   const b=A[i], z=r[i], l=s[i],u=s[i+1],l0=ll?ll[i]:l,u0=ll?ll[i+1]:u;
   if(U[t]&&U[t][i]<=b)continue;
   if(((l-u)&7)===z&&(!uu||uu[i]-u0>=z))B[i]=Math.min(B[i],b+u0);
   if(((u-l)&7)===z&&(!uu||uu[i+1]-l0>=z))B[i+1]=Math.min(B[i+1],b+l0);
  }
  const p=A;A=B;B=p;B.fill(30000,0,r.length+2);
 }
 A=A.map((x,i)=>Math.floor(x/8)-(+( (x&7)<c[0][i] )));
 if(a.some((x,i)=>L[0][i]>x||U[0][i]<x||(x>>3)>A[i]))throw Error("invalid source allowance");
 // A second, forward-only check with precisely the computed per-source allowances.
 let v=Int16Array.from(a,(x,i)=>Math.min(U[0][i],8*A[i]+c[0][i]));
 for(let t=1;t<c.length;t++){
  const r=c[t],s=c[t-1],ll=L[t-1];
  for(let i=0;i<r.length;i++){
   const z=r[i],m=ll?ll[i]:s[i],n=ll?ll[i+1]:s[i+1];
   v[i]=Math.min(U[t]?U[t][i]:36,Math.max(((s[i]-s[i+1])&7)===z?v[i]-n:-1,((s[i+1]-s[i])&7)===z?v[i+1]-m:-1));
  }
  if(v[0]>1)throw Error("forward fails");
 }
 out.push({dep,sweeps:changes.length,...mixed(a,A,L[0],U[0])});
}
return out;
})());
```
