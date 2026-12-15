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

const wheel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
function halves(B,side,extra=[]){ const m=2;
 const w=wheel.filter(p=>p<=B),labels=side===-1?Array.from({length:234},(_,i)=>i-234):Array.from({length:180},(_,i)=>179-i);
 const stages=[new Map([[0,1n]])];let peak=1;
 for(let i=0;i<labels.length;i++){
  const j=labels[i], gap=row[slot+j+(side===1?1:0)],a=stages.at(-1),b=new Map;
  for(const [s,n] of a)for(let d=0;d<gap;d+=m){
   const t=s+d,p=P[k+j]+side*t;if(w.some(q=>p%q===0)||extra.some(([x,q])=>x===j&&p%q===0))continue;b.set(t,(b.get(t)||0n)+n);
  }
  stages.push(b);peak=Math.max(peak,b.size);
 }
 function words(){
  const W=[],stack=[];
  function visit(i,s,tot){
   if(!i){W.push([tot,stack.slice()]);return;}
   const j=labels[i-1], off=j+(side===1?1:0),gap=row[slot+off];
   for(let d=0;d<gap&&d<=s;d+=m)if(stages[i-1].has(s-d)){if(d)stack.push([off,d]);visit(i-1,s-d,tot);if(d)stack.pop();}
  }
  for(const s of stages.at(-1).keys())visit(labels.length,s,s);
  return W;
 }
 return {peak,count:stages.at(-1).values().reduce((a,b)=>a+b,0n),words};
}
function faults(A,B){x.set(row);x[slot]+=A[0]+B[0];for(const [i,d] of [...A[1],...B[1]]) x[slot+i]-=d;
 let a=x,b=y,n=a.length,out=[];
 for(let l=1;l<=235;l++){
  if(l>=172)for(const j of gg[l-172])if(a[j]>4)out.push([j+MIN+l-172,l,a[j]]);
  if(l<235){for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];}
 }return out;
}

const local=[[-10,41],[-5,37],[-3,37]], left41=halves(41,-1).words(), left31=halves(31,-1,local).words(), right31=halves(31,1).words();
const serialize=A=>A.map(a=>JSON.stringify(a)).sort().join("|");
if(left41.length!==17||serialize(left41)!==serialize(left31))throw Error("localization");
if(JSON.stringify(right31)!=="[[0,[]],[6,[[1,6]]],[10,[[1,10]]]]")throw Error("right");
if(457*463*907!==P0+6||191912741%43!==0)throw Error("named primes");
const Lcut=halves(31,-1,[...local,[-3,43]]).words(),Rcut=halves(31,1,[[0,457]]).words();
if(Lcut.length!==13||Rcut.length!==2)throw Error("reduced plates");
function census(L,R){const out=[];for(const l of L)for(const r of R)out.push({l,r,fail:faults(l,r)});return out;}
const full=census(left31,right31),pass=full.filter(a=>!a.fail.length).map(({l,r})=>[l[0],r[0]]);
if(pass.map(String).sort().join("|")!==["0,0","0,6","16,6","22,0","30,6"].sort().join("|"))throw Error("frontier");
const bad=census(Lcut,Rcut).filter(z=>z.l[0]+z.r[0]);const V=new Map;
for(let i=0;i<bad.length;i++)for(const [j,d] of bad[i].fail){const s=[j,d].join();V.set(s,(V.get(s)||0n)|(1n<<BigInt(i)));}
const target=(1n<<BigInt(bad.length))-1n;
if(bad.length!==25||[...V.values()].some(a=>[...V.values()].some(b=>(a|b)===target)))throw Error("two cells");
if((V.get("98,172")|V.get("66,195")|V.get("160,172"))!==target)throw Error("three cells");
console.log({through31plusLocal:full.length,reduced:bad.length+1,pass});
