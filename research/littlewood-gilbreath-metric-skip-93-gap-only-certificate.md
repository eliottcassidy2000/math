# The sign-safe metric skip gives a 93-gap-only certificate

On the first 8,192 prime half-gaps (prime 3 to 84,053), **93 exact individual gaps and no anchors** suffice for all 8,191 later left-wall cells, given the same measured mod-8 triangle colors and global half-gap cap 36. This improves the [222-gap orientation-only observer](https://github.com/eliottcassidy2000/math/blob/ca82b5f898593ac488909fac44bfdb803019b091/research/littlewood-gilbreath-oriented-sibling-source-read-minimum.md) in a gap-only model. It is not a claim of global gap-only optimality, not directly comparable to a mixed anchor/gap budget, and not a derivation of the colors from primality.

Use [Neményi's sign-safe metric skip](https://github.com/eliottcassidy2000/math/blob/c5d35a01d6bf3e7a96c8c273f047a10bfdfb5d04/research/gilbreath-sign-safe-metric-skip-closes-mod-four-panel.md). For raw triple a,b,d, the apex is at most |a−d| by the reverse triangle inequality. Bound this distance using the two outer upper bounds and the opposite lower residues, then round the upper bound *down* in the top cell's independently measured color. Take the minimum of this bound and the ordinary one-row direction bound. There is no equality assumption and no inference of the outer sign from the apex color.

To specify the bank, start with the 222 mandatory source positions of the earlier one-sided orientation model. Sort them by measured source quotient minus its ordinary reverse allowance, breaking ties by increasing position. Remove exactly the first 129. Replay shows that every later wall bound stays at most one. Removing the next source fails already at the first row, so 93 is exact **along this particular nested bank order**, by monotonicity in the measured set. It is an offline certificate.

I also tested adding a safe branch-level refinement: if both child colors force a peak at b, then x=b−a, y=b−d, and x−y=d−a exactly. Before taking the maximum over top orientations one can clip each branch by its corresponding directed outer bound while retaining its ordinary child bound. This does not change the 93 count along the same bank order. It is not needed for the metric certificate.

## Replay

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const M of [8]){
 const mask=M-1, A=new Int16Array(K).fill(30000);
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1]; A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));let prev=30000;
 for(let i=0;i<r.length;i++){
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,b=A[i];
 A[i]=Math.min(prev,((aa-bb)&mask)===c?b+(c+bb-aa)/M:30000);
 prev=((bb-aa)&mask)===c?b+(c+aa-bb)/M:30000;
 } A[r.length]=prev;
 }
 const need=[],fail=[];for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail.push(i);
 if(Math.floor((H-(a[i]&mask))/M)>A[i])need.push(i);
 }
 stats.push({need,A});
}

const {need,A}=stats[0], read=new Uint8Array(K);
const peel=need.slice().sort((i,j)=>(Math.floor(a[i]/8)-A[i])-(Math.floor(a[j]/8)-A[j])||i-j);
function verify(remove,metric,peak){
 for(let k=0;k<peel.length;k++)read[peel[k]]=+(k>=remove);
 let U=new Int16Array(K),V=new Int16Array(K),Z=new Int16Array(K);
 for(let i=0;i<K;i++)U[i]=read[i]?a[i]:H-((H-rows[0][i])&7);
 for(let t=1;t<K;t++){
  const r=rows[t],s=rows[t-1],g=rows[t-2];
  for(let i=0;i<r.length;i++){
   const l=s[i],h=s[i+1],c=r[i];
   let u=((l-h)&7)===c?U[i]-h-((t===1&&h===0)?8:0):-1000,
       v=((h-l)&7)===c?U[i+1]-l-((t===1&&l===0)?8:0):-1000,
       w;
   if(g){
     const a=g[i],b=g[i+1],d=g[i+2];
     const x=(b-a)&7,y=(b-d)&7,la=a+((t===2&&a===0)?8:0),ld=d+((t===2&&d===0)?8:0);
     if(peak&&x!==0&&x!==4&&y!==0&&y!==4&&l===x&&h===y){
        if(u!==-1000)u=Math.min(u,V[i+2]-la);
        if(v!==-1000)v=Math.min(v,V[i]-ld);
     }
     w=Math.max(u,v);
     if(metric){const z=Math.max(V[i]-ld,V[i+2]-la);w=Math.min(w,z-((z-c)&7));}
   }else w=Math.max(u,v);
   if(i===0&&w>1)return t;
   Z[i]=w;
  }
  const old=V;V=U;U=Z;Z=old;
 }
 return 0;
}

for(const peak of [false,true]){
 if(need.length!==222||verify(129,true,peak)!==0||verify(130,true,peak)!==1)throw Error("certificate");
 console.log({peak,certifiedReads:93,nextFailureDepth:1});
}
~~~
