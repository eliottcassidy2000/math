const P0=191913031,L=P0-11000,R=P0+9000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]),k=P.indexOf(P0),MIN=-80,MAX=180,lo=k+MIN-172;
if(P[k-1]!==191912783||lo<0||k+MAX>=P.length)throw Error("anchor");
const gaps=P.slice(lo+1,k+MAX+1).map((v,i)=>v-P[lo+i]),slot=k-lo-1;
const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function base(G){let x=gaps.slice();x[slot]=G;for(let j=1;j<172;j++)x=step(x);return x;}
function edge(x){let e=[];for(const v of x){const f=[v];for(const u of e)f.push(Math.abs(f.at(-1)-u));e=f;}return e;}
const g=j=>0<=j&&j<=65?63:96<=j&&j<=97?3:104<=j&&j<=108?4:0;
function guard(x){
 let bad=[],n=0;
 for(let d=0;d<=63;d++,x=step(x))
  for(let j=MIN+1;j<=MAX;j++)
   if(g(j)<=d&&d<=Math.max(g(j),g(j-1))){
    if(d)n++;
    if(x[j-MIN-d]>4)bad.push([j,d,x[j-MIN-d]]);
   }
 if(n!==143)throw Error(n);
 return bad;
}
const band=(x,i,j)=>x.slice(i-MIN,j+1-MIN),sig=x=>edge(band(x,43,68));

const row=Int16Array.from(gaps);
const gg=Array.from({length:64},()=>[]);
for(let d=0;d<64;d++)for(let j=MIN+1;j<=MAX;j++)if(g(j)<=d&&d<=Math.max(g(j),g(j-1)))gg[d].push(j-MIN-d);
const x=new Int16Array(row.length),y=new Int16Array(row.length);
function score(G,j,H) {
 x.set(row);x[slot]=G;x[slot+j]=H;let a=x,b=y,n=a.length,f=0;
 for(let l=1;l<=235;l++){
  if(l>=172)for(const i of gg[l-172])if(a[i]>4)f++;
  if(l<235){for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];}
 }return f;
}
function toll(a){let s=0;while(a.length){s+=a.at(-1);a=step(a);}return s;}
const trim=gaps.slice(slot-234,slot);

const donors=[];
for(let j=-234;j<0;j++) for(let d=12;d<row[slot+j];d+=12) donors.push([j,d]);
const apex=new Int16Array(235), orig=row.slice(slot-234,slot+1);
function wall(j,d,k,e){apex.set(orig);apex[234+j]-=d;apex[234+k]-=e;apex[234]+=d+e;
 for(let n=234;n;n--)for(let i=0;i<n;i++)apex[i]=Math.abs(apex[i+1]-apex[i]);return apex[0];}
function score2(j,d,k,e){
 x.set(row);x[slot]+=d+e;x[slot+j]-=d;x[slot+k]-=e;
 let a=x,b=y,n=a.length;
 for(let l=1;l<=235;l++){
  if(l>=172)for(const i of gg[l-172])if(a[i]>4)return false;
  if(l<235){for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];}
 }return true;}
const A=[];let n=0,m=0;
for(let i=0;i<donors.length;i++)for(let j=i+1;j<donors.length;j++){
 const [l,d]=donors[i],[r,e]=donors[j];if(l===r)continue;n++;
 if(wall(l,d,r,e)>4)continue;m++;
 if(score2(l,d,r,e)){
  const C=[];let moved=0;
  for(let j=l;j<0;j++){const p=P[k+j]-(d+(j>=r?e:0));if(p!==P[k+j])moved++;if(mark[p-L])C.push([j,p]);}
  A.push({l,d,r,e,moved,C});
 }
}
if(n!==25678||m!==682||A.length)throw Error('inner census');

{
const inner=[],outside=[];
for(let j=-slot;j<=row.length-slot-1;j++)if(j!==0)
 for(let d=12;d<row[slot+j];d+=12)(j>=-234&&j<0?inner:outside).push([j,d]);
const ggRe=gg, x1=new Int16Array(row.length),y1=new Int16Array(row.length);
function sign(a,b){return a>b?a-b:b-a;}
function edgeTape(j,d){
 const a=row.slice(slot-234,slot),n=a.length,B=new Int16Array(n);a[n+j]-=d;
 for(let l=n-1;l>=0;l--){B[n-1-l]=a[l];for(let z=0;z<l;z++)a[z]=sign(a[z+1],a[z]);}
 return B;
}
function scoreEx(j,d,k,e){
 x1.set(row);x1[slot]+=d+e;x1[slot+j]-=d;x1[slot+k]-=e;let a=x1,b=y1,n=a.length;
 for(let l=1;l<=235;l++){
  if(l>=172)for(const i of ggRe[l-172])if(a[i]>4)return [i+MIN+l-172,l];
  if(l<235){for(let i=0;i<n-1;i++)b[i]=sign(a[i+1],a[i]);n--;const c=a;a=b;b=c;}
 }return null;}
const outer=[],bad=new Map();
let pass=0;
for(const [l,d] of inner){
 const T=edgeTape(l,d);
 for(const [r,e] of outside){let a=248+d+e;for(const t of T)a=sign(a,t);if(a>4)continue;pass++;
  const badAt=scoreEx(l,d,r,e);if(badAt){const key=badAt.join();bad.set(key,(bad.get(key)||0)+1);continue;}
  const C=[];let moved=0;
  for(let j=Math.min(l,r);j<=Math.max(0,r);j++){
   const sh=-(j>=l?d:0)-(j>=r?e:0)+(j>=0?d+e:0);
   if(!sh)continue;const p=P[k+j]+sh;moved++;if(mark[p-L])C.push([j,p]);}
  outer.push({l,d,r,e,moved,C});
 }
}
if(inner.length!==228||outside.length!==175||pass!==522)throw Error('mixed census');
const results=outer.map(o=>[o.l,o.d,o.r,o.e,o.moved]);
if(JSON.stringify(results)!=='[[-43,12,22,12,65],[-9,12,10,36,19],[-9,12,22,12,31]]'||outer.some(z=>!z.C.some(([j,p])=>j===-2&&p===191912755)))throw Error('passing witnesses');
}
{
const ans=[];let trials=0,passesBoundary=0;
for(let j=-234;j<0;j++){
 const H=row[slot+j];
 for(let d=12;d<H;d+=12){
  const T=trim.slice();T[T.length+j]-=d;const E=edge(T),S=E.reduce((a,b)=>a+b,0);
  for(let e=12;248+d+e<=S+4;e+=12){trials++;let x=248+d+e;for(const a of E)x=Math.abs(x-a);if(x>4)continue;passesBoundary++;
   if(!score(248+d+e,j,H-d))ans.push([j,d,e,S]);}
 }
}
if(ans.length||trials!==14||passesBoundary!==14)throw Error('remote census');
}
console.log({twoInside:25678,oneInside:39900,guardPasses:3,remoteTrials:14});
