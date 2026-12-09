// node replay.js
(()=>{
const F=255;

const masks=Array.from({length:8},(_,k)=>Array.from({length:256},(_,i)=>i).filter(i=>i.toString(2).replaceAll('0','').length===k));
function profile(A) {
 const p=Array(256).fill(0),ts=[];
 for(const m of masks[3]){let ns=[];for(let x=m;x;x&=x-1)ns.push(31-Math.clz32(x&-x));let [a,b,c]=ns;
  if((A[a]>>b&1)===(A[b]>>c&1)&&(A[b]>>c&1)===(A[c]>>a&1))ts.push(m);
 }
 let c5=0,d33=0,d35=0,c7=0;
 const dp=new Int16Array(8*256);
 for(let a=0;a<8;a++){
  for(let m=0;m<256;m++)if((m&((1<<(a+1))-1))===0){
   if(!m){dp[m*8+a]=1;continue;}
   let nn=m;while(nn){let b=31-Math.clz32(nn&-nn);nn&=nn-1;
    const t=m^(1<<b);let ways=0;for(let q=(t||(1<<a))&~A[b];q;q&=q-1){let j=31-Math.clz32(q&-q);ways+=dp[t*8+j];}
    dp[m*8+b]=ways;
   }
   const len=masks[4].includes(m)?4:masks[6].includes(m)?6:0;
   if(len){let ways=0;for(let v=m&~A[a];v;v&=v-1)ways+=dp[m*8+(31-Math.clz32(v&-v))];if(len===4){p[m|(1<<a)]=ways;c5+=ways;}else c7+=ways;}
  }
 }
 for(let i=0;i<ts.length;i++){d35+=p[F^ts[i]];for(let j=0;j<i;j++)if(!(ts[i]&ts[j]))d33++}
 return [ts.length,c5,d33,d35,c7];
}

function canon(A){
 const n=A.length;
 let pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
 let lab=z=>{const m=[...new Set(z)].sort();return z.map(k=>m.indexOf(k));};
 let clr=lab(A.map(pop)),groups;
 for(;;){
  const k=1+Math.max(...clr);groups=Array(k).fill(0);for(let i=0;i<n;i++)groups[clr[i]]|=1<<i;
  const D=lab(A.map((x,i)=>clr[i]+groups.map(g=>pop(x&g)).join('')));
  if(1+Math.max(...D)===k)break;clr=D;
 }
 let best=Infinity,ord=[];
 // Exhaust exactly the permutations within invariant groups.
 function walk(m,i,out){
  const d=ord.length;if(d===n){best=Math.min(out,best);return;}
  if(!m){walk(groups[i+1],i+1,out);return;}
  const ix=d*(d-1)/2;
  for(let z=m;z;z&=z-1){const v=z&-z,a=31-Math.clz32(v);let add=0;for(let j=0;j<d;j++)add|=((A[ord[j]]>>a)&1)<<(ix+j);
   ord.push(a);walk(m^v,i,out|add);ord.pop();
  }
 }
 walk(groups[0],0,0);return best;
}
function strong(A){const F=(1<<A.length)-1;let r=1;for(let k=0;k<A.length;k++)for(let i=0;i<A.length;i++)if(r>>i&1)r|=A[i];if(r!==F)return false;
 let u=1;for(let k=0;k<A.length;k++)for(let i=0;i<A.length;i++)if(A[i]&u)u|=1<<i;return u===F;}
let S=[[0]];
for(let N=2;N<=8;N++){
 let X=new Map();for(const A of S)for(let m=0;m<1<<(N-1);m++){
 let B=A.map((a,i)=>a|(((m>>i&1)^1)<<(N-1))).concat(m);
 const k=canon(B);if(!X.has(k))X.set(k,B);
 }S=[...X.values()];console.log({N,iso:S.length});
}
function checkH(A){
 const Z=new Float64Array(2048);
 for(let s=1;s<=255;s++)for(let i=0;i<8;i++)if(s>>i&1){
  const t=s^(1<<i);if(!t){Z[8*s+i]=1;continue;}
  for(let j=0;j<8;j++)if(A[i]>>j&1)Z[8*s+i]+=Z[8*t+j];
 }
 return Z.slice(2040).reduce((a,b)=>a+b,0);
}
let D=new Map(),W=0;
for(const A of S)if(strong(A)){
 W++;const p=profile(A),k=p.slice(0,4).join(),H=1+2*(p[0]+p[1]+p[4])+4*(p[2]+p[3]);
 if(H!==checkH(A))throw Error('independent Hamiltonian path count');
 if(!D.has(k))D.set(k,new Map());const t=D.get(k);if(!t.has(H))t.set(H,A);
}
const ranges=[];
for(const [k,x] of D)for(const i of x.keys())if(!x.has(i-2)){let j=i;while(x.has(j+2))j+=2;ranges.push({tag:k,i,j,len:(j-i)/2+1,n:8});}
console.log({W,B:D.size,top:ranges.sort((a,b)=>b.len-a.len).slice(0,12),world:ranges.filter(x=>x.len>=2&&(x.i<=105&&105<=x.j||x.i<=145&&145<=x.j))});
if(S.length!==6880||W!==6008||D.size!==2166||Math.max(...ranges.map(z=>z.len))!==5)throw Error("order-eight fibre census");
if(ranges.some(z=>z.len>=2&&([105,145].some(x=>z.i<=x&&x<=z.j))))throw Error("full ledger hole");
const blocks=new Map();
for(const [k,v] of D){const [a,b,c,d]=k.split(",").map(Number),s=1+2*(a+b)+4*(c+d);if(!blocks.has(s))blocks.set(s,new Set());const R=blocks.get(s);for(const h of v.keys())R.add(h);}
if(!Array.from({length:15},(_,i)=>325+2*i).every(x=>blocks.get(241).has(x)))throw Error("order-eight scalar band");
globalThis.scalar8=blocks;

})()
;(()=>{

function strong(a){let F=(1<<a.length)-1;for(let v=0;v<a.length;v++){let r=1<<v;for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(r>>j&1)r|=a[j];if(r!==F)return false;}return true;}
function h(A){let n=A.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(s>>i&1){let t=s^(1<<i);if(!t)D[s*n+i]=1;else for(let j=0;j<n;j++)if(A[i]>>j&1)D[s*n+i]+=D[t*n+j];}
return D.slice(F*n).reduce((s,x)=>s+x,0);}

function sig(A){
 let n=A.length,F=(1<<n)-1,C=Array(8).fill(0),tri=[];
 for(let s=1;s<=F;s++){
   let V=[];for(let i=0;i<n;i++)if(s>>i&1)V.push(i);
   if(V.length<3||V.length%2===0)continue;
   const v=V.shift(), cb=(i,mask)=>{if(!mask)return A[i]>>v&1; let t=0;for(let j of V)if((mask>>j&1)&&(A[i]>>j&1))t+=cb(j,mask^(1<<j));return t;};
   const k=cb(v,s^(1<<v));C[V.length+1]+=k;if(V.length===2&&k)tri.push(s);
 }
 let match=0;for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))match++;
 return [C[3],C[5],C[7],match];
}
for(let n of [7]){
 const forced=Array(n).fill(0);for(let i=0;i<n;i++)forced[i]|=1<<((i+1)%n);
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(forced[i]>>j&1)&&!(forced[j]>>i&1))es.push([i,j]);
 const hist={},block=new Map(),fine=new Map();
 for(let m=0;m<1<<es.length;m++){const A=[...forced];for(let k=0;k<es.length;k++){let [i,j]=es[k];if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 const H=h(A);const w=sig(A);
 if(1+2*(w[0]+w[1]+w[2])+4*w[3]!==H)throw Error('cycle identity');
 const key=[w[0],w[3]].join();if(!fine.has(key))fine.set(key,new Set());fine.get(key).add(H);
  const short=1+2*w[0]+4*w[3];if(!block.has(short))block.set(short,new Set());block.get(short).add(H); if((H===105||H===145)) (hist[H]??=new Set()).add([w[0],w[3]].join());
 }
 let widest=0;
 for(const p of fine.values()){
  if([105,145].some(t=>p.has(t)&&(p.has(t-2)||p.has(t+2))))throw Error("order-seven full ledger hole");
  for(const a of p)if(!p.has(a-2)){let b=a;while(p.has(b+2))b+=2;widest=Math.max(widest,(b-a)/2+1);}
 }if(widest!==7)throw Error("order-seven widest");
 globalThis.scalar7=block;
}
})()
;(()=>{

// These are arithmetic claims, not assumptions from the candidate bank.
const bands=[];
for(const [n,M] of [[7,scalar7],[8,scalar8]])for(const [p,t] of M)for(const a of t)if(!t.has(a-2)){
 let b=a;while(t.has(b+2))b+=2;if(b>a)bands.push([n,p,a,b]);
}
const chain=[];for(let x=59;x<=575;){
 const best=bands.filter(z=>z[2]<=x&&x<=z[3]).sort((u,v)=>v[3]-u[3])[0];
 if(!best)throw Error("missing greed certificate "+x);
 chain.push(best);x=best[3]+2;
}
if(chain.length!==44)throw Error("greedy cardinality");
let hpos=59;
for(const [n,p,a,b] of chain){
 if(!(a<=hpos&&hpos<=b))throw Error("uncovered join");
 const t=(n===7?scalar7:scalar8).get(p);
 for(let h=a;h<=b;h+=2)if(!t?.has(h))throw Error("missing profile witness "+[n,p,h]);
 hpos=b+2;
}
if(hpos!==577)throw Error("end");
console.log("Verified 44 overlapping or abutting fixed-short-score intervals, 59 through 575.");

})()
;(()=>{
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
function prof(A,a){
let n=A.length,V=[...Array(n).keys()],D=V.filter(x=>x!==a),H=0,E=0,S=0,K=0,L=0,Q=0,R=0;
for(const p of perm(V))if(p.slice(1).every((v,i)=>A[p[i]][v])){H++;E+=+(p.at(-1)===a);S+=+(p[0]===a);}
for(const p of perm(D)){
 const F=p.slice(1).flatMap((v,i)=>A[p[i]][v]?[]:[i+1]);if(!F.length)K++;
 for(let j=0;j<=D.length;j++)if(!F.length||F.length===1&&F[0]===j){
 L++;Q+=+(j===D.length||A[a][p[j]]);R+=+(j===0||A[p[j-1]][a]);}
}
return {H,E,S,K,L,Q,R,J:H+4*K-E-S+L-Q-R,u:Q-K-L,v:R-K-L};
}
function board(n,m){
let A=Array.from({length:n},()=>Array(n).fill(0));let k=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=1-(m>>k&1);A[j][i]=1-A[i][j];k++;}
return A;
}

function pad(A,a){return A.map((r,i)=>r.concat(+(i!==a))).concat([A.map((_,i)=>+(i===a)).concat(0)]);}
for(const [n,m,w,H] of [[6,150,12,139],[7,38,66,141]]) {
 let A=board(n,m);for(let i=0;i<n;i++)A[i].push(1-(w>>i&1));A.push([...Array(n)].map((_,i)=>w>>i&1).concat(0));
 const p=prof(A,n);
 if(p.H!==H||p.Q!==171||p.E!==19||p.K!==25)throw Error('one-sided seed');
 A=pad(A,n);if(prof(A,n).H!==292+H-140)throw Error('one-step lift');
}


for(const [m,w,H] of [[1368,48,135],[408,48,137],[408,36,139]]){
 let A=board(6,m);for(let i=0;i<6;i++)A[i].push(1-(w>>i&1));A.push([...Array(6)].map((_,i)=>w>>i&1).concat(0));
 const {K,L,Q,R,E,S,H:M}=prof(A,6);
 if([K,L,Q,R,E,S,M].join()!==[45,432,174,303,30,15,H].join())throw Error("three-count full profile");
}
})()

