'use strict';

const D=[1,3,7,9],Ix=new Map(D.map((d,i)=>[d,i])), L=2000000;
function primeWords(L){
 const bad=new Uint8Array(L+1);for(let p=2;p*p<=L;p++)if(!bad[p])for(let j=p*p;j<=L;j+=p)bad[j]=1;
 const list=[];for(let p=3;p<=L;p+=2)if(p!==5&&!bad[p])list.push(p);return list;
}
function calc(W){
 const C=Array.from({length:4},()=>Array(4).fill(0));
 W.forEach((x,i)=>C[Ix.get(x%10)][Ix.get(W[(i+1)%W.length]%10)]++);
 const J=C.map((r,i)=>r.map((x,j)=>x-C[j][i]));return {n:W.length,C,J,a:J[1][2],b:J[2][3],c:J[3][1]};
}
const W=primeWords(L), observed=calc(W);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const ps=[10,30,210,2310].map(m=>{
 const w=Array.from({length:m},(_,i)=>i).filter(x=>gcd(x,m)===1);
 const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const coefficients=pairs.map(([a,b])=>w.map((_,i)=>w.reduce((s,x,j)=>{
  const u=Ix.get(x%10),v=Ix.get(w[(j+i+1)%w.length]%10);
  return s+Number(u===a&&v===b)-Number(u===b&&v===a);
 },0)));
 const vals=[.2,.4,.6,.7,.8,.9,.95,.99].map(t=>[t,coefficients.map(r=>r.reduceRight((s,x)=>x+t*s,0))]);
 return {m,coefficients:m<211?coefficients:undefined,vals};
});

const binom=(n,k)=>{let x=1n;if(k<0||k>n)return 0n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
function factorOne(p){
 let A=p.map(BigInt);while(A.at(-1)===0n)A.pop();
 let k=0;
 while(A.reduce((s,x)=>s+x,0n)===0n){let b=[],c=0n;for(let i=0;i<A.length-1;i++){c+=A[i];b.push(c);}A=b;k++;}
 return {A,k};
}
function positive(P){
 const {A,k}=factorOne(P), d=A.length-1;
 const u=Array.from({length:d+1},(_,j)=>A.slice(0,j+1).reduce((s,x,i)=>s+x*binom(d-i,j-i),0n));
 return {k,d,min:String(u.reduce((a,b)=>a<b?a:b)),ok:u.every(x=>x>0n)};
}
const pol=ps.find(q=>q.m===210).coefficients;
const signCert=[pol[0],pol[1],pol[3]].map(positive);


function ok(x){if(!x)throw Error("certificate failed");}
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];}
const I=[0,1,2,3],pairs=I.flatMap(i=>I.slice(i+1).map(j=>[i,j])), perms4=perms(I);
function flow(a,b,c){return [[0,a-c,b-a,c-b],[c-a,0,a,-c],[a-b,-a,0,b],[b-c,c,-b,0]];}
const chamber=new Set();
for(const q of perms4){
 const z=q.indexOf(0),J=flow(q.indexOf(1)-z,q.indexOf(2)-z,q.indexOf(3)-z);
 ok(J.every(x=>x.reduce((a,b)=>a+b,0)===0));
 const H=perms4.filter(p=>p.every((x,i)=>!i||J[p[i-1]][x]>0)).length;
 ok(H===5);
 chamber.add(pairs.map(([i,j])=>Number(J[i][j]>0)).join(""));
}
ok(chamber.size===24&&signCert.every(x=>x.ok));
ok(JSON.stringify(observed.J)===JSON.stringify(flow(747,3376,-2689)));
function prefixes(L){
 const W=primeWords(L), X=Array.from({length:4},()=>Array(4).fill(0));
 const add=(a,b,s)=>{X[a][b]+=s;X[b][a]-=s;};
 const goal=[1,1,-1,1,1,1];
 let v=Ix.get(W[0]%10),l=v,last=null;
 for(const p of W.slice(1)){
  const w=Ix.get(p%10);add(l,v,-1);add(l,w,1);add(w,v,1);
  if(!pairs.every(([a,b],i)=>Math.sign(X[a][b])===goal[i]))last=p;
  l=w;
 }
 return {last,J:X};
}
const extended=prefixes(10000000);ok(extended.last===1901);
const ghost=[17,25,37,55,41,61,91].map(x=>x%10);
const X=Array.from({length:10},()=>Array(10).fill(0));
ghost.forEach((x,i)=>{const y=ghost[(i+1)%ghost.length];X[x][y]++; X[y][x]--;});
ok(X[7][5]===1&&X[5][1]===1&&X[1][7]===1);
const short=ghost.filter(x=>x!==5);ok(calc(short).J.every(row=>row.every(x=>x===0)));
function deviations(e){
 const D=new Set();for(let m=1;m<e;m++){const n=Math.sqrt(e*e-m*m);
   if(n>0&&Number.isInteger(n)&&m!==n)D.add(2*m*n);}
 return D;
}
const S=deviations(65);ok([...S].sort((a,b)=>a-b).join(",")==="2016,3000,3696,4056");
function star(S){
 for(const x of S)for(const y of S)if(x>y&&new Set([x,y,x+y,x-y]).size===4&&S.has(x+y)&&S.has(x-y))return true;
 return false;
}
ok(!star(S));
const basis=[7,25,42]; // four-edge indexing is independent; enumerate even supports directly below.
const fanoPatterns={};for(let z=1;z<64;z++){
 const vent=I.map(()=>0);let w=0;pairs.forEach(([a,b],i)=>{if((z>>i)&1){vent[a]++;vent[b]++;w++;}});
 if(vent.every(v=>v%2===0))fanoPatterns[w]=(fanoPatterns[w]||0)+1;
}
ok(fanoPatterns[3]===4&&fanoPatterns[4]===3);
const result={observed,extended,signCertificate:signCert,chambers:chamber.size,ghost,deviations65:[...S].sort((a,b)=>a-b),fanoPatterns};
if(typeof console!=="undefined") console.log(JSON.stringify(result,null,2));
