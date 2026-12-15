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
const ans=[];let tests=0;
for(let j=-234;j<0;j++){
 const H=row[slot+j];for(let d=12;d<H;d+=12){
  tests++;
  if(!score(248+d,j,H-d)){
   const t=trim.slice();t[t.length+j]-=d;
   const firstComposite = P.slice(k+j,k).map(p=>p-d).find(p=>mark[p-L]);
   ans.push([j,H,d,toll(t),firstComposite]);
  }
 }
}
if(toll(trim)!==252||JSON.stringify(ans.map(x=>x.slice(0,3)))!==JSON.stringify([[-43,36,12],[-9,22,12],[-2,14,12]]))throw Error(JSON.stringify(ans));
let masks=[];
for(const h of [10,16,34,40]){
 const a=[];for(let G=4;G<=256;G+=4)if(!score(G,1,h))a.push(G);
 masks.push([h,a.length,a.slice(-4)]);
}
if(JSON.stringify(masks)!==JSON.stringify([[10,55,[208,212,252,256]],[16,62,[236,240,244,248]],[34,64,[244,248,252,256]],[40,64,[244,248,252,256]]]))throw Error(JSON.stringify(masks));
console.log({tests,ans,masks,failed:score(260,1,16)});
