const witness=[4306,43009,66616,133252,17157,45316,99585,8713,133232,100496,26692,5898,84001,132258,168976,16994,135748,90376];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
if(witness.reduce((s,x)=>s+pc(x),0)!==88)throw Error('witness edges');
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){const a=witness[i]>>j&1,b=witness[j]>>i&1,c=pc(witness[i]&witness[j]);if(a!==b||c>2||a&&c)throw Error('witness geometry');}
{const N=18, types=[[3,12],[3,5],[3],[]];
const P=[3,5,9,17,6,10,18,12,20,24], pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function search(missing){
 const labels=P.filter(x=>!missing.includes(x));
 const s=Array.from({length:5},(_,i)=>4-labels.filter(x=>x>>i&1).length);
 for(let i=0;i<5;i++)for(let j=0;j<s[i];j++)labels.push(1<<i);
 while(labels.length<12)labels.push(0);
 const A=new Int32Array(N),deg=new Uint8Array(N);
 const add=(a,b)=>{A[a]|=1<<b;A[b]|=1<<a;deg[a]++;deg[b]++;};
 const del=(a,b)=>{A[a]^=1<<b;A[b]^=1<<a;deg[a]--;deg[b]--;};
 for(let i=1;i<=5;i++)add(0,i);
 for(let j=0;j<12;j++)for(let i=0;i<5;i++)if(labels[j]>>i&1)add(i+1,j+6);
 const ok=(a,b)=>{
   if(deg[a]===5||deg[b]===5||(A[a]&A[b]))return false;
   for(let S=A[a];S;S&=S-1)if(pop(A[31-Math.clz32(S&-S)]&A[b])>=2)return false;
   for(let S=A[b];S;S&=S-1)if(pop(A[31-Math.clz32(S&-S)]&A[a])>=2)return false;
   return true;
 };
 let n=0,solution=null;
 function dfs(mask){
   n++;
   let pick=-1, choices,score=100;
   for(let a=6;a<N;a++)if(mask>>a&1){
      const list=[];for(let b=6;b<N;b++)if(b!==a&&(mask>>b&1)&&!(A[a]>>b&1)&&ok(a,b))list.push(b);
      const req=5-deg[a];
      if(list.length<req)return false;
      let bin=1;for(let j=0;j<req;j++)bin=bin*(list.length-j)/(j+1);
      if(bin<score){pick=a;choices=list;score=bin;}
   }
   if(pick===-1){solution=Array.from(A);return true;}
   const left=5-deg[pick],rem=mask^(1<<pick);
   function choose(i,k){
     if(!k)return dfs(rem);
     for(let j=i;j<=choices.length-k;j++){const b=choices[j];if(!ok(pick,b))continue;add(pick,b);if(choose(j+1,k-1))return true;del(pick,b);}
     return false;
   }
   return choose(0,left);
 }
 const sat=dfs(((1<<18)-1)^63);
 return {missing,labels,n,sat,solution};
}
const r=types.map(search);if(r.some(x=>x.sat)||r.map(x=>x.n).join()!=='194,224,401,602')throw Error('5-regular branch');console.log({regular:r.map(x=>x.n)});}
{const a=6,b=11,N=18;
const pp=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pp.push([i,j]);const idx=Array.from({length:6},()=>Array(6).fill(0));pp.forEach(([i,j],k)=>idx[i][j]=idx[j][i]=k);
const perm=[];function gen(A,L){if(!L.length){perm.push([A[0],pp.map(([i,j])=>idx[A[i]][A[j]])]);return;}for(const s of L)gen([...A,s],L.filter(x=>x!==s));}gen([],Array.from({length:6},(_,i)=>i));
function pop(m){let n=0;for(;m;m&=m-1)n++;return n;}
function types(p,ones){const seen=new Set(),P=[];for(let m=0;m<1<<15;m++)if(!seen.has(m)&&pop(m)===p){
 P.push(m);const bits=pp.map((_,i)=>i).filter(i=>m>>i&1);
 for(const [v,pr] of perm) if(!ones||v===0)seen.add(bits.reduce((s,i)=>s|(1<<pr[i]),0));
}return P;}
function search(m,ones,need){
 const labs=pp.filter((_,i)=>m>>i&1).map(([i,j])=>[i,j]);if(ones)labs.push([0]);
 const A=new Int32Array(N),d=new Int8Array(N);
 const add=(a,b)=>{A[a]|=1<<b;A[b]|=1<<a;d[a]++;d[b]++;};
 const del=(a,b)=>{A[a]^=1<<b;A[b]^=1<<a;d[a]--;d[b]--;};
 for(let i=0;i<6;i++)add(0,i+1);
 for(let i=0;i<11;i++)for(const j of labs[i])add(7+i,j+1);
 const ok=(a,b)=>{
   if(d[a]>=6||d[b]>=6||A[a]&A[b])return false;
   for(let s=A[a];s;s&=s-1)if(pop(A[31-Math.clz32(s&-s)]&A[b])>=2)return false;
   for(let s=A[b];s;s&=s-1)if(pop(A[31-Math.clz32(s&-s)]&A[a])>=2)return false;
   return true;
 };
 let calls=0;
 function go(mask,num){
   calls++;
   if(num>=need)return Array.from(A);
   let ub=0, pick=-1, min=99, choices;
   for(let a=7;a<N;a++)if(mask>>a&1){
     const L=[];for(let b=7;b<N;b++)if(b!==a&&(mask>>b&1)&&!(A[a]>>b&1)&&ok(a,b))L.push(b);
     ub+=Math.min(6-d[a],L.length);
     const score=L.length;if(score<min){min=score;pick=a;choices=L;}
   }
   if(num+Math.floor(ub/2)<need)return null;
   const rem=mask^(1<<pick),limit=Math.min(6-d[pick],choices.length);
   function choose(i,howMany,chosen){
     if(!howMany)return go(rem,num+chosen);
     for(let j=i;j<=choices.length-howMany;j++){const b=choices[j];if(!ok(pick,b))continue;add(pick,b);const z=choose(j+1,howMany-1,chosen);if(z)return z;del(pick,b);}
     return null;
   }
   for(let j=limit;j>=0;j--){const z=choose(0,j,j);if(z)return z;}return null;
 }
 const host=go(((1<<N)-1)^127,0);return {host,calls,m,ones};
}
let charts=0,calls=0;for(const ones of [0,1])for(const m of types(11-ones,ones)){const r=search(m,ones,17+ones);charts++;calls+=r.calls;if(r.host)throw Error('21/22 incidences');}if(charts!==61||calls!==404801)throw Error('label-bank audit');console.log({charts,calls});}
{const P=x=>{let s=0;for(;x;x&=x-1)s++;return s;},M=Array.from({length:32},(_,i)=>i).filter(i=>P(i)%2===0);
const C=M.map(x=>M.reduce((a,y,i)=>a|((P(x^y)===4?1:0)<<i),0));const out={};
for(let m=0;m<65536;m++)if(P(m)===5){
 let d=[];for(let i=0;i<16;i++)if(m>>i&1)d.push(P(C[i]&m));d.sort();
 if(d.join()==="2,2,2,2,2"&&!out.pentagon)out.pentagon=m;
 if(d.join()==="1,2,2,2,3"&&!out.squarePendant)out.squarePendant=m;
}
for(const [type,m] of Object.entries(out)){
 const V=Array.from({length:16},(_,i)=>i).filter(i=>!(m>>i&1)), A=V.map(i=>V.reduce((a,j,b)=>a|((C[i]>>j&1)<<b),0));
 const lists=Array.from({length:6},()=>[]);
 for(let S=1;S<2048;S++){
   const R=V.map((_,i)=>i).filter(i=>S>>i&1);
   if(R.length>5||R.some(i=>A[i]&S)||R.some(i=>R.some(j=>i!==j&&P(A[i]&A[j])>1)))continue;
   if(A.some(a=>P(a&S)>2))continue;
   lists[R.length].push(S);
 }
const expected=type==='pentagon'?[0,11,15,5,0,0]:[0,11,15,7,1,0];
 if(lists.map(x=>x.length).join()!==expected.join())throw Error(type);
 if(type==='squarePendant'&&lists[3].filter(x=>P(x & lists[4][0])<=1).length!==2)throw Error('four-set packing');
 console.log({type,counts:expected});
}}
