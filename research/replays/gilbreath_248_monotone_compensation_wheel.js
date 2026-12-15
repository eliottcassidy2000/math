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

function analyze(delta, limit){
 const wheel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97].filter(q=>q<=limit&&delta%q);
 const states=[new Map([[0,1n]])];
 for(let j=-234;j<0;j++){
  const next=new Map();
  for(const [z,n] of states.at(-1))for(let d=0;d<row[slot+j];d+=delta){
   const u=z+d;
   if(wheel.some(p=>(P[k+j]-u)%p===0))continue;
   next.set(u,(next.get(u)||0n)+n);
  }
  states.push(next);
 }
 const end=states.at(-1), count=[...end.values()].reduce((a,b)=>a+b,0n);
 const ans=[];
 function trace(t,u,path,total){
  if(!t){
   for(const [j,d]of path)gaps[slot+j]-=d;
   const f=guard(base(248+total));
   for(const [j,d]of path)gaps[slot+j]+=d;
   ans.push([total,path,f.length,f]);
  }else{
   const j=t-235;
   for(let d=0;d<row[slot+j]&&d<=u;d+=delta)
      if(states[t-1].has(u-d))trace(t-1,u-d,d?[...path,[j,d]]:path,total);
  }
 }
 if(count<1000n)for(const u of end.keys())trace(234,u,[],u);
 if(count<1000n&&Number(count)!==ans.length)throw Error("trace mismatch");
 return {delta,limit,count:count.toString(),max:Math.max(...end.keys()),width:Math.max(...states.map(d=>d.size)),ans};
}

const a=analyze(2,41).ans,check=analyze(2,43).ans.filter(([n])=>n>0);
const v=a.find(([n,,f])=>n&&f===0);
const X=Array.from({length:234},(_,i)=>i-234).flatMap(j=>{const u=P[k+j]-v[1].filter(([k1])=>k1<=j).reduce((s,[k2,d])=>s+d,0);return u%43===0?[[j,u]]:[];});
const m=new Map();for(let i=0;i<check.length;i++)for(const [j,d,h] of check[i][3]){
 const k=j+':'+d;m.set(k,(m.get(k)||0)|(1<<i));}
const opt=new Map([[0,[]]]);for(const [k,s]of m)for(const [r,t]of [...opt])if(!opt.has(r|s)||opt.get(r|s).length>t.length+1)opt.set(r|s,[...t,k]);
const full=(1<<check.length)-1;const chosen=["98:0","66:7"];
if(a.length!==17||check.length!==6||v[0]!==22||X.length!==1||X[0][0]!==-3||X[0][1]!==191912741||
  [...m.values()].includes(full)||chosen.reduce((r,k)=>r|m.get(k),0)!==full)throw Error("threshold or gate count");
if(analyze(12,11).count!=="2"||analyze(6,17).count!=="9")throw Error("coarser chart");
console.log({wheel41:a.length,wheel43:check.length+1,phantom:v,markedComposite:X,necessaryGuardCells:chosen});
