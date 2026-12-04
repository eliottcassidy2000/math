
const E=n=>Array.from({length:n},(_,a)=>Array.from({length:n-a-2},(_,i)=>[a,a+i+2])).flat();
function make(n){
 const es=E(n), full=(1<<n)-1, dp=new Int32Array((full+1)*n), nb=new Int32Array(n);
 const calc=(mask,from=-1,to=-1)=>{
  nb.fill(0);for(let j=0;j<n-1;j++)nb[j]|=1<<(j+1);
  es.forEach(([a,b],k)=>{if(mask>>k&1)nb[b]|=1<<a;else nb[a]|=1<<b;});
  if(from>=0){nb[from]^=1<<to;nb[to]^=1<<from;}
  dp.fill(0);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  for(let s=1;s<full;s++){for(let v=s;v;v&=v-1){
    const i=31-Math.clz32(v&-v), count=dp[s*n+i];if(!count)continue;
    for(let u=nb[i]&~s;u;u&=u-1){const bit=u&-u,j=31-Math.clz32(bit);dp[(s|bit)*n+j]+=count;}
  }}
  let h=0;for(let i=0;i<n;i++)h+=dp[full*n+i];return h;
 };
 return {calc,es};
}

function from(n,a){
 const out=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?1:0));
 for(let k=0;k<E(n).length;k++)if(a>>k&1){let [i,j]=E(n)[k];out[i][j]=0;out[j][i]=1;}
 return out;
}
const def=m=>{const n=m.length,M=(1<<n)-1,D=Array.from({length:M+1},()=>Array(n).fill(0)),B=Array.from({length:M+1},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=B[1<<i][i]=1;
 for(let mask=1;mask<M;mask++)for(let i=0;i<n;i++)if(mask>>i&1)for(let j=0;j<n;j++)if(!(mask>>j&1)){
  if(m[i][j]) D[mask|(1<<j)][j]+=D[mask][i];
  if(m[j][i]) B[mask|(1<<j)][j]+=B[mask][i];
 }
 return {H:D[M].reduce((x,y)=>x+y,0),D:(a,b)=>{let z=0;for(let s=1;s<M;s++)z+=D[s][a]*B[M^s][b];return z}};
};
function extend(lo,hi,prev){
 const {n,a}=prev;
 const edge=make(n), cores=[a,...Array.from({length:2**edge.es.length},(_,i)=>i).filter(i=>i!==a&&edge.calc(i)===lo)];
 for(const c of cores){
  const P=from(n,c), o=def(P);if(o.H!==lo)throw Error("mismatch");
  const sig=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>P[i][j]?(o.D(i,j)+o.D(j,i))/2:0));
  for(let m=0;m<1<<n;m++) {
   let w=0,cut=[];
   for(let i=0;i<n;i++)if(m>>i&1)for(let j=0;j<n;j++)if(!(m>>j&1)&&P[i][j]){w+=sig[i][j];cut.push([i,j,sig[i][j]]);}
   if(lo+2*w===hi){const Q=P.map((r,j)=>[...r,m>>j&1?0:1]);Q.push([...Array.from({length:n},(_,j)=>(m>>j)&1),0]);
    if(def(Q).H!==hi)throw Error("bad cut");return {lo,hi,n,c,m,cut};}
  }
 }
 return [lo,hi,null];
}

const assert=(b,m)=>{if(!b)throw Error(m);};
const fs=require("node:fs"), atlas=JSON.parse(fs.readFileSync(require("node:path").join(__dirname,"atlas.json"),"utf8"));
const hh={};
for(let n=1;n<=7;n++){
 let t=make(n), a=hh[n]=new Int32Array(2**t.es.length);
 for(let z=0;z<a.length;z++)a[z]=t.calc(z);
}
for(let h=1;h<=211;h+=2){
 if(h===7||h===21){assert(!atlas[h],"gap row");continue;}
 const {n,a}=atlas[h];
 assert(make(n).calc(a)===h,"path count: "+h);
 for(let k=1;k<n;k++)assert(!hh[k].includes(h),"not minimum: "+h);
}
for(let h of [7,21])for(let k=1;k<=7;k++)assert(!hh[k].includes(h),"small gap");
function square(n,base,edges){
 const t=make(n), ids=edges.map(([x,y])=>t.es.findIndex(([a,b])=>a===x&&b===y));
 return Array.from({length:1<<ids.length},(_,z)=>t.calc(base^ids.reduce((b,x,i)=>b^((z>>i&1)<<x),0)));
}
assert(String(square(6,41,[[2,5]]))==="31,43","43 arc");
assert(String(square(8,609,[[1,7]]))==="183,211","211 arc");
assert(String(square(7,14600,[[0,2],[1,3],[4,6]]))==="73,91,111,133,37,57,65,93","7 board cube");
const israil=new Set([57,73,91,111,133,157]);
for(let k=1;k<=3;k++){
 let best=0; const a=hh[7], es=E(7);
 const rec=(live,start)=>{if(live.length<k){for(let i=start;i<es.length;i++)rec([...live,i],i+1);return}
  const mask=live.reduce((z,k)=>z|(1<<k),0), bits=Array.from({length:1<<k},(_,i)=>live.reduce((z,v,j)=>z|((i>>j&1)<<v),0));
  for(let f=0;f<a.length;f++)if(!(f&mask)){
   const s=new Set();for(let b of bits)if(israil.has(a[f|b]))s.add(a[f|b]);best=Math.max(best,s.size);
  }
 };
 rec([],0);assert(best===[0,2,4,5][k],"cube coverage");
}
assert(extend(13,31,atlas[13]).m===19,"positive cut witness");
assert(extend(43,57,atlas[43])[2]===null,"43 cut wall");
assert(extend(157,183,atlas[157])[2]===null,"157 cut wall");
function hc(word){
 let w=0n,H=1n,before=0n;
 for(let bit of word){if(bit==="1"){w=2n*w+1n;before=1n;}else{H+=w+before;w*=2n;before=0n;}}
 return H;
}
for(let i=1;i<=6;i++)for(let j=1;j<=6;j++){
 const p=2n**BigInt(i),q=2n**BigInt(j),v=4n*p*q;
 const rows=[v+4n*p+q+1n,v+2n*p+2n*q+1n,v+3n*p+3n*q+3n,v+p+4n*q+1n];
 for(let a=0;a<4;a++){
   let bits=a.toString(2).padStart(2,"0"),s="1"+"0".repeat(i)+bits+"1".repeat(j)+"0";
   assert(hc(s)===rows[a],"apex formula");
   if(s.length<=10){
    let n=s.length+1, P=from(n,0);for(let k=0;k<n-1;k++)if(s[k]==="1"){P[k][n-1]=0;P[n-1][k]=1;}
    assert(BigInt(def(P).H)===rows[a],"independent apex check");
   }
 }
}
const pp=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71], natural=Array.from({length:15},(_,i)=>i+1);
const squareEdges=P=>P.flatMap((a,i)=>P.slice(i+1).filter(b=>Number.isInteger(Math.sqrt(a+b))).map(b=>[a,b]));
function comps(P){
 const edges=squareEdges(P), rest=new Set(P), sizes=[];
 while(rest.size){
    const s=[...rest][0], q=[s];rest.delete(s);
    for(let i=0;i<q.length;i++){for(let [a,b] of edges){
       let k=a===q[i]?b:b===q[i]?a:null;if(rest.delete(k))q.push(k);
    }}
    sizes.push(q.length);
 }
 return sizes;
}
assert(String(comps(natural.slice(0,14)))==="14"&&squareEdges(natural.slice(0,14)).length===13,"S14");
assert(String(comps(pp))==="15"&&squareEdges(pp).length===14,"Ogg tree");
assert(String(comps(pp.filter(p=>![29,41,59,71].includes(p))))==="8,3","Baby components");
assert(squareEdges(natural).length===15&&[1,3,6,10,15].every((x,i,a)=>Number.isInteger(Math.sqrt(x+a[(i+1)%a.length]))),"triangular pentagon");

function recEdits(n,h,end){
 const t=make(n), core=[];
 for(let a=0;a<2**t.es.length;a++)if(t.calc(a)===h)core.push(a);
 let hits=0, monotone=0, minPositive=Infinity;
 function attachment(P,d){
  const w=P.map((r,i)=>r.map((b,j)=>b?(d.D(i,j)+d.D(j,i))/2:0)),arr=[];
  for(let s=0;s<1<<n;s++){let x=0;for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1))x+=w[i][j];arr.push(2*x);}
  return arr;
 }
 for(const a of core){
   const P=from(n,a), d=def(P), first=attachment(P,d);
   minPositive=Math.min(minPositive,...first.filter(x=>x>0));
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
     const middle=h+(P[i][j]?1:-1)*(d.D(j,i)-d.D(i,j));
     if(middle>end)continue;
     const Q=P.map(r=>r.slice());Q[i][j]^=1;Q[j][i]^=1;
     const e=def(Q);assert(e.H===middle,"flip identity");
     attachment(Q,e).forEach((inc,s)=>{if(middle+inc===end){hits++;if(middle>=h||h+first[s]<=end)monotone++;}});
   }
 }
 return [core.length,minPositive,hits,monotone];
}
assert(String(recEdits(6,43,57))==="86,46,258,0","minimum two-move witnesses: 43→57");
assert(String(recEdits(7,157,183))==="157,164,0,0","no two-move witnesses: 157→183");
function follow(n,mask,steps){
 let P=from(n,mask),values=[def(P).H];
 for(let e of steps){if(typeof e==="number"){
  let s=e, n=P.length;
  P=P.map((r,i)=>[...r,1-((s>>i)&1)]);
  P.push([...Array.from({length:n},(_,i)=>(s>>i)&1),0]);
 }else{let [i,j]=e;P[i][j]^=1;P[j][i]^=1;}values.push(def(P).H);}
 return values;
}
assert(String(follow(6,92,[[0,3],55]))==="43,33,57","43→33→57");
assert(String(follow(7,1436,[[0,2],[0,3],64]))==="157,131,81,183","157→131→81→183");

console.log("Passed: 104 minimum witnesses, switch cube, extension walls, apex counts, square-sums.");
