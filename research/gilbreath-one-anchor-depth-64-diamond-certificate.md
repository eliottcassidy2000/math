# A single prime anchor certifies the measured Gilbreath wall and binary reset

On the first 8,192 half-gaps starting at prime 3, supply cap 36 and the observed mod-8 colors **only through depth 64**, including the wall colors in those rows. The single extra source read **prime 11 at cut 3** certifies every later wall cell and a full binary reset at depth 64. No individual gap reads and no color observations below row 64 are needed. Without that anchor, the same verifier misses four wall bounds, starting at depth 1. This is not an unconditional proof or a lower bound for all verifiers.

This crosses [shared-middle diamond propagation](https://github.com/eliottcassidy2000/math/blob/0d00d49bd2146b298506e56755aef13156a791cd/research/weil-gilbreath-diamond-source-closure-mixed-54.md) with [Hardy's raised sibling floors and stored interior caps](https://github.com/eliottcassidy2000/math/blob/c1f45033414127123bc9a4f32ccb70e85a1469e3/research/hardy-gilbreath-two-sided-residue-tolls-57-valid-reads.md). It is a different measurement model from [the wall-free depth-64 reset](https://github.com/eliottcassidy2000/math/blob/640c45e9e3bc13b033f5bddfd0a49c961164e006/research/euler-gilbreath-wall-free-reset-at-depth-64.md): here the color input includes the wall, but it uses only a single exact source read beyond the supplied cap and colors.

## Certificate

1. Keep residue intervals in the first 32 rows. In each two-row patch, enumerate three actual grandparent values and calculate their two differences and the apex. Retain only tuples satisfying all six domains; replace each domain by the hull of its supported values. Run ten forward/reverse sweep pairs. Every eligible initial tape survives every update. In particular, the inferred interior caps are not the measured heights.
2. The lower endpoints of the first three source gaps are 1,1,2. The anchor gives their sum (11−3)/2=4, so all three must equal these lower endpoints. Leave the rest of the source bounds untouched.
3. For every compatible direction x−y=z, the bound is U_x−L_y; take the maximum among compatible directions, then intersect with the stored upper endpoint where available. The control runs the same forward pass without step 2. The actual values survive by induction; no identity discards the middle variable.
4. All 64 positive-depth wall caps are at most 1 with the anchor, and the largest cap anywhere at depth 64 is 1. From that row onward integer differences of 0 and 1 stay binary and coincide with XOR (Rule 90 in the sheared coordinates). No later measured colors are used. The anchored first half-gap is also 1, which handles the depth-zero input to the leading column.

One reason the anchor is enough: a separate directed reverse-allowance replay with the same shallow domains identified just three nonautomatic source allowances, at indices 0,1,2. They require exact upper bounds 1,1,2. This reverse calculation is not needed to verify the witness below.

## Standalone replay

The exact prime fold generates the supplied colors through row 64; only those residue classes are then passed to the replay. The anchor value 11 is explicitly supplied separately.

```js
console.log((()=>{
function raw(K=8192){
const sv=new Uint8Array(85000),p=[];for(let n=2;p.length<K+2;n++)if(!sv[n]){p.push(n);for(let j=n*n;j<sv.length;j+=n)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),c=[Uint8Array.from(a,x=>x&7)],b=a.slice();
for(let t=1;t<=64;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){b[i]=Math.abs(b[i]-b[i+1]);row[i]=b[i]&7;}c.push(row);}
return c;
}
function diamond(C,D,passes){
const L=C.slice(0,D+1).map(r=>Int16Array.from(r)), U=C.slice(0,D+1).map(r=>Int16Array.from(r,x=>36-((36-x)&7)));
for(let i=0;i<L[0].length;i++)if(!L[0][i])L[0][i]=8;
const l=new Int16Array(6),u=new Int16Array(6),lo=new Int16Array(6),hi=new Int16Array(6),v=new Int16Array(6);const rt=[0,0,0,1,1,2],idx=[0,1,2,0,1,0],counts=[];
function sweep(t,rev){
  let changed=0,n=L[t+2].length;
  for(let k=0;k<n;k++){let j=rev?n-1-k:k;
    for(let s=0;s<6;s++){l[s]=L[t+rt[s]][j+idx[s]];u[s]=U[t+rt[s]][j+idx[s]];lo[s]=99;hi[s]=-1;}
    if(l.every((x,s)=>x===u[s]))continue;
    for(let a=l[0];a<=u[0];a+=8)for(let b=l[1];b<=u[1];b+=8){
     const x=Math.abs(a-b);if(x<l[3]||x>u[3]||((x-l[3])&7))continue;
     for(let c=l[2];c<=u[2];c+=8){
      const y=Math.abs(b-c),z=Math.abs(x-y);if(y<l[4]||y>u[4]||((y-l[4])&7)||z<l[5]||z>u[5]||((z-l[5])&7))continue;
      v[0]=a;v[1]=b;v[2]=c;v[3]=x;v[4]=y;v[5]=z;
      for(let s=0;s<6;s++){lo[s]=Math.min(lo[s],v[s]);hi[s]=Math.max(hi[s],v[s]);}
     }
    }
    if(hi[5]<0)throw Error("empty diamond");
    for(let s=0;s<6;s++)if(lo[s]!==l[s]||hi[s]!==u[s]){L[t+rt[s]][j+idx[s]]=lo[s];U[t+rt[s]][j+idx[s]]=hi[s];changed++;}
  }return changed;
}
for(let k=0;k<passes;k++){let v=0;for(let t=0;t<D-1;t++)v+=sweep(t,false);for(let t=D-2;t>=0;t--)v+=sweep(t,true);counts.push(v);if(!v)break;}
return {L,U,counts};
}
const c=raw(),{L,U}=diamond(c,32,10);
if(Array.from(L[0].slice(0,3)).join()!=="1,1,2")throw Error("source minima");
const sum=(11-3)/2;if(sum!==L[0][0]+L[0][1]+L[0][2])throw Error("anchor sum");
const cap=U[0].slice();for(let i=0;i<3;i++)cap[i]=L[0][i];
function wall(v){
 v=v.slice();let h=0,first=-1,reset=-1;
 for(let t=1;t<c.length;t++){
  const r=c[t],s=c[t-1],ll=L[t-1];let max=0;
  for(let i=0;i<r.length;i++){
   const z=r[i],m=ll?ll[i]:s[i],n=ll?ll[i+1]:s[i+1];
   v[i]=Math.min(U[t]?U[t][i]:36,Math.max(((s[i]-s[i+1])&7)===z?v[i]-n:-1,((s[i+1]-s[i])&7)===z?v[i+1]-m:-1));
   if(v[i]<(L[t]?.[i]??z))throw Error("infeasible cap");
   max=Math.max(max,v[i]);
  }
  if(v[0]>1){h++;if(first<0)first=t;}
  if(reset<0&&max<=1)reset=t;
 }return {h,first,reset};
}
let yes=wall(cap),no=wall(U[0]);
if(yes.h!==0||no.first!==1||c.length!==65||yes.reset!==64||no.h!==4)throw Error(JSON.stringify({yes,no}));
return {yes,no};
})());
```
