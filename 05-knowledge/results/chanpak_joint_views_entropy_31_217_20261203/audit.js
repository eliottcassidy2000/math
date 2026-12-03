"use strict";

const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
const free=n=>pairs(n).filter(([i,j])=>j>=i+2);
function board(n,back,op=false){
 const A=Array(n).fill(0),F=new Set(back.map(x=>x.join(',')));
 for(const [a,b] of pairs(n)){const f=b===a+1||(!op)!==F.has([a,b].join(','));if(f)A[a]|=1<<b;else A[b]|=1<<a;}return A;
}
const revPath=A=>A.map((_,i)=>A.reduce((s,x,j)=>s|(((x>>(A.length-1-i))&1)<<(A.length-1-j)),0));
const converse=A=>A.map((_,i)=>A.reduce((s,x,j)=>s|(((x>>i)&1)<<j),0));
function ordFlip(A,a,b){const B=A.slice();B[a]^=1<<b;B[b]^=1<<a;return B;}
function paths(A){const n=A.length,N=1<<n,F=new Int32Array(n*N);
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let x=1;x<N;x++)for(let a=0;a<n;a++){
  let k=F[x*n+a];if(!k)continue;for(let r=A[a]&~x;r;r&=r-1){const z=r&-r;F[(x|z)*n+31-Math.clz32(z)]+=k;}
 }let h=0;for(let a=0;a<n;a++)h+=F[(N-1)*n+a];return h;}
function ranks(A,S,T){const B=Array(A.length).fill(0);let r=0;
 for(let m=S;m;m&=m-1){const a=31-Math.clz32(m&-m);let x=A[a]&T;while(x){const j=31-Math.clz32(x);if(!B[j]){B[j]=x;r++;break;}x^=B[j];}}
 return r;
}
function entropy(A,S){const T=((1<<A.length)-1)^S;return ranks(A,S,T)+ranks(A,T,S);}
const cutTable=A=>Array.from({length:(1<<(A.length-1))-1},(_,i)=>entropy(A,i+1));
const profile=A=>pairs(A.length).map(([i,j])=>[i,j,paths(ordFlip(A,i,j))]);
function census(){
 const L=[[0,2],[3,5]],R=[[0,2],[4,6]];
 const targets=[
  ["S245",board(10,L)],["S217",board(10,R)],["P245",board(10,L,true)],["P217",board(10,R,true)],
  ["31small",ordFlip([2,4,33,7,15,91,31],2,4)],["217small",ordFlip([2,12,41,81,39,75,151,63],0,2)]];
 return targets.map(([nm,A],i)=>{
  const e=cutTable(A), B=targets[i^1][1], q=e.map((v,j)=>v===entropy(B,j+1)?0:j+1).filter(Boolean);
  const p=profile(A),h={};for(const [, ,k] of p)h[k]=(h[k]||0)+1;
  return {nm,A,height:paths(A),delta:q.length,first:q.slice(0,8),witness:p.filter(([,,k])=>[29,31,33,189,215,217,219,231,245,259].includes(k)),h};
 });
}

function plen(A,cap=Infinity){const n=A.length,N=(1<<n)-1;let h=0;
 function dfs(a,s){if(h>=cap)return;if(s===N){h++;return;}for(let r=A[a]&~s;r;r&=r-1){let b=r&-r;dfs(31-Math.clz32(b),s|b);if(h>=cap)return;}}
 for(let a=0;a<n&&h<cap;a++)dfs(a,1<<a);return h;
}
function isStrong(A){let m=1;for(;;){let k=m;for(let r=m;r;r&=r-1)k|=A[31-Math.clz32(r&-r)];if(k===m)break;m=k;}if(m!==((1<<A.length)-1))return false;
 const B=converse(A);m=1;for(;;){let k=m;for(let r=m;r;r&=r-1)k|=B[31-Math.clz32(r&-r)];if(k===m)break;m=k;}return m===((1<<A.length)-1);}
function coreRec(){
 function code(A){const n=A.length,N=(1<<n)-1,Q=free(n);let low=Infinity,p=[];
 function dfs(a,s){p.push(a);if(s===N){let x=0;for(let i=0;i<Q.length;i++){let [j,k]=Q[i];x+=((A[p[j]]>>p[k])&1)*2**i;}low=Math.min(low,x);}else for(let r=A[a]&~s;r;r&=r-1){let k=r&-r;dfs(31-Math.clz32(k),s|k);}p.pop();}
 for(let a=0;a<n;a++)dfs(a,1<<a);return low;}
 function fromCode(n,x){let P=free(n);return board(n,P.filter((_,i)=>!(Math.floor(x/2**i)&1)));}
 let R=[[2,4,1]],counts=[],covered=[],W=[];
 for(let n=3;R.length;n++){
  if(n>14)throw Error('too far');
  counts.push(R.length); const seen=new Map();
  for(let A of R)if(paths(A)===31){covered.push(A);for(let [i,j,h] of profile(A))if([29,33,217].includes(h)) W.push({A,i,j,h});}
  for(let A of R)for(let s=1;s<(1<<n)-1;s++){
   const U=A.map((v,i)=>v|((s>>i&1)?0:1<<n)).concat([s]);
   if(!isStrong(U)||plen(U,32)>31)continue;
   const c=code(U);if(!seen.has(c))seen.set(c,fromCode(n+1,c));
  }R=[...seen.values()];
 }
 return {counts,covered,W};
}

function countCapped(A,cap=218){const n=A.length,N=1<<n,F=new Uint16Array(n*N);for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let x=1;x<N;x++)for(let a=0;a<n;a++){
  let k=F[x*n+a];if(!k)continue;for(let r=A[a]&~x;r;r&=r-1){const z=r&-r,j=(x|z)*n+31-Math.clz32(z);F[j]=Math.min(cap,F[j]+k);}
 }let h=0;for(let a=0;a<n;a++)h+=F[(N-1)*n+a];return Math.min(cap,h);}
function pad(A,l,r){const n=A.length,B=board(n+l+r,[]);for(let [i,j] of pairs(n))if(!(A[i]>>j&1)){B[l+i]^=1<<(l+j);B[l+j]^=1<<(l+i);}return B;}
function directObstruction(){
 const D=coreRec();let ticks=0,observed={},maxN=0,minDiff=1000,best=[];
 for(const A of D.covered){
  const n=A.length,L=[];
  for(const [i,j] of pairs(n))L.push([A,i,j,'core']);
  for(let k=1;k<=8;k++)for(let i=0;i<n;i++){L.push([pad(A,k,0),0,k+i,'left']);L.push([pad(A,0,k),i,n+k-1,'right']);}
  for(let l=1;l<=8;l++)for(let r=1;l+r<=9;r++){L.push([pad(A,l,r),0,n+l+r-1,'both']);}
  for(const [B,i,j,t] of L){maxN=Math.max(maxN,B.length);const k=countCapped(ordFlip(B,i,j),1000);if(k===217)throw Error('found hit');ticks++;observed[t]=(observed[t]||0)+1;if(k<1000){let d=Math.abs(k-217);if(d<minDiff){minDiff=d;best=[];}if(d===minDiff)best.push({k,n:B.length,i,j,t});}}
 }
 return {counts:D.counts,ncores:D.covered.length,ticks,maxN,observed,minDiff,best};
}

function chart(A,a,b,i=0,j=3){
 const n=A.length,N=(1<<n)-1,p=[];let answer=null;
 function f(x,w){p.push(x);if(w===N){if((p[i]===a&&p[j]===b)||(p[i]===b&&p[j]===a)){const R=p.map(u=>p.reduce((s,v,j)=>s|(((A[u]>>v)&1)<<j),0));
 if(!(R[i]>>j&1))answer={path:p.slice(),R};}}else for(let m=A[x]&~w;m&&!answer;m&=m-1){const t=m&-m;f(31-Math.clz32(t),w|t);}p.pop();}
 for(let z=0;z<n&&!answer;z++)f(z,1<<z);return answer;
}
function corners(A,e,f,g){return [0,1,2,3,4,5,6,7].map(x=>{let B=A;[e,f,g].forEach(([i,j],k)=>{if(x>>k&1)B=ordFlip(B,i,j);});return paths(B);});}
function fullEntropyOwners(A,e){
 const n=A.length,P=pairs(n),T=cutTable(A);let C=board(n,[]),R=[];const E=P.map(([i,j])=>[(1<<i)|(1<<j),entropy(A,(1<<i)|(1<<j))]);
 for(let x=0;x<(1<<P.length);x++){
 if(x){const [i,j]=P[31-Math.clz32(x&-x)];C=ordFlip(C,i,j);}
 if(!E.every(([m,k])=>entropy(C,m)===k))continue;
 if(!T.every((k,i)=>entropy(C,i+1)===k))continue;
  R.push([C,paths(C),paths(ordFlip(C,...e))]);
 }return R;
}

function inv(A,obs=[0,3],target=null){
 const n=A.length,all=(1<<n)-1, unseen=free(n).filter(([i,j])=>!obs.includes(i)&&!obs.includes(j));
 const pp=pairs(n).map(([i,j])=>[i,j,all^((1<<i)|(1<<j)),entropy(A,(1<<i)|(1<<j))]);
 const r2=(a,b)=>a===0&&b===0?0:(a===0||b===0||a===b)?1:2;
 const singles=A.map((_,i)=>entropy(A,1<<i)),T=cutTable(A), C=A.slice(),live=[],short=[];
 let m=0, survivors1=0,survivors2=0,final=0;
 for(let x=0;x<(1<<unseen.length);x++){
  if(x){const [i,j]=unseen[31-Math.clz32(x&-x)];C[i]^=1<<j;C[j]^=1<<i;}
  if(C.some((r,i)=>(r===0||r===(all^(1<<i))?1:2)!==singles[i]))continue;
  survivors1++;
  let ok=true;
  for(const [i,j,S,e] of pp){const r=C[i]&S,s=C[j]&S;if(r2(r,s)+r2(r^S,s^S)!==e){ok=false;break;}}
  if(!ok)continue;
  survivors2++;if(short.length<100)short.push([C.slice(),target===null?null:paths(ordFlip(C,...obs)),paths(C)]);
  for(let j=0;j<T.length;j++){if(entropy(C,j+1)!==T[j]){ok=false;break;}}
  if(!ok)continue;
  final++;
  const p=target===null?[]:profile(C).filter(x=>x[2]===target);
  if(live.length<10)live.push([C.slice(),paths(C),p]);
 }return {n,obs,unseen:unseen.length,first:survivors1,second:survivors2,final,live,short};
}

function main(){
 const L=[[0,2],[3,5]],R=[[0,2],[4,6]],S=board(10,L),T=board(10,R),U=board(10,L,true),V=board(10,R,true),Z=ordFlip(V,0,3);
 function reflect(A){const n=A.length,C=converse(A);return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(C[n-1-i]>>(n-1-j)&1)<<j).reduce((a,b)=>a|b));}
 function view(A,i){return free(A.length).filter(([u,v])=>i===u||i===v).map(([u,v])=>A[u]>>v&1).join('');}
 const menus=pairs(10).filter(([i,j])=>[S,reflect(S)].map(A=>view(A,i)+':'+view(A,j)).sort().join()!==[T,reflect(T)].map(A=>view(A,i)+':'+view(A,j)).sort().join());
 const Q=[42,4,41,18,39,10],Qwrong=[10,12,57,16,35,11];
 if([S,T,U,V,Z,Q,Qwrong].map(paths).join()!=='9,9,245,217,219,33,33'||menus.length!==16||entropy(S,11)!==5||entropy(T,11)!==3)throw Error('views');
 if(cutTable(Q).join()!==cutTable(Qwrong).join()||paths(ordFlip(Q,0,3))!==31||paths(ordFlip(Qwrong,0,3))!==29)throw Error('shadow');
 if([S,T].some(A=>profile(A).some(x=>[31,217].includes(x[2]))))throw Error('literal shortcut');
 const q=inv(Q,[0,3],31),z=inv(Z,[0,3],217);
 if(q.second!==1||z.second!==6||z.final!==1||z.short.filter(([A])=>entropy(A,52)===5).length!==1||z.live[0][2].join()!=='0,3,217')throw Error('joint reconstruction');
 function changed(A){const E=cutTable(A),B=cutTable(ordFlip(A,0,3));const C=E.flatMap((x,i)=>x===B[i]?[]:[i+1]);return [C.length,pairs(A.length).filter(([a,b])=>C.every(s=>(s>>a^s>>b)&1))];}
 const changes=[Q,Z].map(changed);if(JSON.stringify(changes)!=='[[7,[[0,3]]],[64,[[0,3]]]]')throw Error('cut localization');
 const T8=[198,212,200,211,229,207,128,0],E1=ordFlip(T8,2,4),E2=ordFlip(T8,5,7),F8=ordFlip(E1,5,7);
 if([T8,E1,E2,F8].map(paths).join()!=='31,37,209,217'||!isStrong(E2)||!isStrong(F8))throw Error('two-flip square');
 const common=inv(E2,[2,5],null), goals=profile(E2).filter(a=>[31,217].includes(a[2]));
 if(common.second!==6||common.final!==1||JSON.stringify(goals)!=='[[2,4,217],[5,7,31]]'||common.short.filter(([A])=>entropy(A,7)===6&&entropy(A,22)===5).length!==1)throw Error('strong common switchyard');
 const finite=directObstruction();if(finite.ticks!==632||finite.maxN!==16)throw Error('global size');
 return {menus,q,z,changes,finite,common,goals,square:[T8,E1,E2,F8],neighborhoods:census(),phaseCube:corners(V,[3,5],[4,6],[0,3])};
}
const result=main();
console.log(JSON.stringify(result,null,2));
