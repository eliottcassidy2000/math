"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}
function board(n,mask) {
 const a=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||(mask&1)){a[i]|=1<<j;}else{a[j]|=1<<i;}if(j!==i+1)mask>>=1;}return a;
}function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(let b of perms(a.filter((_,j)=>j!==i)))yield[a[i],...b];}
function key(A,p){let k=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)k=2*k+(A[p[i]]>>p[j]&1);return k;}
function reflect(A){let n=A.length,R=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&A[n-1-j]>>(n-1-i)&1)R[i]|=1<<j;return R;}
function converse(A){let n=A.length;return A.map((r,i)=>((1<<n)-1)^r^(1<<i));}
function degree(A){return A.map(x=>x.toString(2).replace(/0/g,"").length);}
function rem(A,v){let p=A.map((_,i)=>i).filter(i=>i!==v);return p.map(i=>p.reduce((z,j,k)=>z|((A[i]>>j&1)<<k),0));}
function cycleMasks(A,L){let out=[];for(let m=1;m<(1<<A.length);m++){let p=A.map((_,i)=>i).filter(i=>m>>i&1);if(p.length!==L)continue;
for(let a of perms(p.slice(1))){let w=[p[0],...a];if(w.every((x,i)=>A[x]>>w[(i+1)%L]&1))out.push(m);}}return out;}
function isStrong(A){let n=A.length;for(let test of [A,converse(A)]){let R=1;
for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(R>>i&1)R|=test[i];if(R!==(1<<n)-1)return false;}return true;}
function charts(n){
 const ps=[...perms([...Array(n).keys()])], M=new Map();
 for(let m=0;m<2**((n-1)*(n-2)/2);m++){
  const A=board(n,m), keys=ps.map(p=>key(A,p)),k=Math.min(...keys);let row=M.get(k);
  if(!row){const id=key(A,ps[0]),opp=converse(A),sc=k===Math.min(...ps.map(p=>key(opp,p)));row={A,m,k,H:h(A),aut:keys.filter(x=>x===id).length,tc:0,blue:0,closed:0,bc:0,sc,strong:isStrong(A),degree:degree(A),deck:A.map((_,i)=>h(rem(A,i))).sort((a,b)=>a-b),odd:[3,5].map(L=>cycleMasks(A,L).length)};M.set(k,row);}
  row.tc++;const close=(A[n-1]&1)!==0; if(close)row.closed++;if(A.every((r,i)=>r===reflect(A)[i])){row.blue++;if(close)row.bc++;}
 }
 return [...M.values()].sort((a,b)=>a.H-b.H||a.blue-b.blue||a.k-b.k);
}
function check(x){if(!x)throw Error("check failed");}
function eq(a,b){check(JSON.stringify(a)===JSON.stringify(b));}
const F4=charts(4),F5=charts(5),F6=charts(6),F=F4.concat(F5,F6);
eq([F4.length,F5.length,F6.length],[4,12,56]);
for(const r of F)check(r.H===r.aut*r.tc);
eq([...new Set(F4.map(r=>r.H))],[1,3,5]);
eq([...new Set(F5.map(r=>r.H))],[1,3,5,9,11,13,15]);
for(let n=4;n<=6;n++)check(!F.some(r=>r.A.length===n&&(r.H===7||r.H===21)));
const core=F5.filter(r=>[9,13].includes(r.tc));
eq(core.map(x=>[x.H,x.tc,x.blue,x.closed,x.bc,x.deck,x.odd]),[
 [9,9,1,5,1,[1,1,5,5,5],[3,1]],
 [9,9,3,5,1,[1,3,3,5,5],[3,1]],
 [13,13,3,10,2,[3,3,5,5,5],[4,2]]
]);
eq(F5.find(x=>x.H===15&&x.aut===3).deck,core[2].deck);
for(const r of F5)check(r.deck.reduce((a,b)=>a+b,0)===5+4*r.odd[0]);
const S=F6.filter(r=>r.tc===9&&r.strong);
eq(S.map(r=>[r.H,r.aut,r.sc,r.closed]),[[27,3,false,6],[27,3,false,6]]);
eq(Math.min(...[...perms([0,1,2,3,4,5])].map(p=>key(converse(S[0].A),p))),S[1].k);
const PA=[22,44,88,49,98,69,11],ps=[...perms([0,1,2,3,4,5,6])],id=p=>key(PA,p);
check(h(PA)===189&&ps.filter(p=>id(p)===id(ps[0])).length===21);
const views=new Map();
for(const p of ps)if(p.slice(0,-1).every((u,i)=>PA[u]>>p[i+1]&1)){
 const A=p.map(u=>p.reduce((w,v,j)=>w|((PA[u]>>v&1)<<j),0));
 views.set(key(A,[0,1,2,3,4,5,6]),A);
}
const pRows=[...views.values()], blue=A=>A.every((x,i)=>x===reflect(A)[i]);
eq([pRows.length,pRows.filter(blue).length,pRows.filter(A=>A[6]&1).length,pRows.filter(A=>A[6]&1).filter(blue).length],[9,3,8,2]);

// Compare generating functions with literal strong-component words.
const alphabet=[
 ["s",1,1,1,"s",1],["c",3,1,3,"c",1],["a",5,9,9,"a",1],["b",5,9,9,"b",3],
 ["d",6,9,27,"e",0],["e",6,9,27,"d",0],["p",7,9,189,"p",3],
 ["r",5,3,15,"r",3],["t",5,13,13,"t",3]
];
const T=18,bank=Array.from({length:T+1},()=>({9:[0,0,0,0],13:[0,0,0,0]}));
function walk(n,v,H,list){
 if(v===9||v===13){
  let s=list.every((r,i)=>r[0]===list[list.length-1-i][4]), br=0;
  if(s){br=1; for(let i=0;i<list.length/2;i++)br*=2*i+1===list.length?list[i][5]:list[i][2];}
  let a=bank[n][v];a[0]++;a[1]+=Number(s);a[2]+=br;a[3]+=Number(H===v);
 }
 for(let r of alphabet)if(n+r[1]<=T&&[1,3,9,13].includes(v*r[2]))walk(n+r[1],v*r[2],H*r[3],[...list,r]);
}
walk(0,1,1,[]);
const Q=Array.from({length:T+1},(_,i)=>i===0?1:0);
for(let n=1;n<=T;n++)Q[n]=(Q[n-1]??0)+(Q[n-3]??0);
const R=Q.map((_,i)=>i%2?0:Q[i/2]);
const mult=(A,B)=>Q.map((_,n)=>A.slice(0,n+1).reduce((s,x,j)=>s+x*B[n-j],0));
const q2=mult(Q,Q),q3=mult(q2,Q),r2=mult(R,R),at=(X,i)=>X[i]??0;
for(let n=0;n<=T;n++){
 let C=at(r2,n-10)+at(r2,n-11)+at(r2,n-13);
 eq(bank[n][9],[2*at(q2,n-5)+2*at(q2,n-6)+at(q2,n-7)+at(q3,n-10),
 2*at(R,n-5)+at(R,n-7)+C,4*at(R,n-5)+3*at(R,n-7)+3*C,2*Math.max(0,n-4)]);
 eq(bank[n][13],[at(q2,n-5),at(R,n-5),3*at(R,n-5),Math.max(0,n-4)]);
}
console.log({n5:core,n6:S,selectedAllOrderRows:bank.slice(5,11)});
