"use strict";

function audit(n) {
 const P=[], id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,full=N-1,tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const refl=x=>tau.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0);
 const cls=new Int32Array(N).fill(-1), C=[], cyc=[];
 function rows(x){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||((x>>id[i][j])&1))a[i]|=1<<j;else a[j]|=1<<i;}return a;}
 for(let x=0;x<N;x++)if(cls[x]<0){let a=rows(x),p=[],k=C.length,g=0;
 function dfs(used){if(p.length===n){let y=0;for(let i=0;i<m;i++){let [j,l]=P[i];y|=((a[p[j]]>>p[l])&1)<<i;}if(cls[y]===-1){cls[y]=k;g++;}else if(cls[y]!==k)throw Error('group');return;}
 let bits=used? a[p.at(-1)]&~used:(1<<n)-1;
 while(bits){let b=bits&-bits;bits^=b;p.push(31-Math.clz32(b));dfs(used|b);p.pop();}}
 dfs(0);C.push(x);let t=n*(n-1)*(n-2)/6;for(let row of a){let d=0;for(;row;row&=row-1)d++;t-=d*(d-1)/2;}cyc.push(t);}

 const score=[], pol=[], csg=x=>{for(const u of x)if(u)return u>0?1:-1;throw Error('zero');};
 const count=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
 const deg=Array(n).fill(0);
 for(const [i,j] of P){deg[i]++;deg[j]++;}
 const fixed=Array.from({length:n},(_,i)=>+(i!==n-1));
 function voltage(x){let r=deg.map(y=>-y);for(let i=0;i<m;i++){let [a,b]=P[i];r[x>>i&1?a:b]+=2;}return r;}
 function scorePoly(x){let p=Array(n).fill(0);for(const r of rows(x))p[count(r)]++;return p;}
 for(const x of C){let p=scorePoly(x); pol.push(p);score.push(p.join(','));}
 function scoreOK(a,b){let p=pol[a],q=pol[b],r=q.map((x,i)=>x-p[n-1-i]);if(r.every(x=>!x))return true;
 for(let i=0;i<n-1;i++)for(let j=0;j<n-1;j++)if(i!==j){let d=r.slice();d[i]++;d[i+1]--;d[j]--;d[j+1]++;if(d.every(x=>!x))return true;}
 return false;}
 function blueToken(p){
  return Array.from({length:Math.floor((n+1)/2)},(_,j)=>
   n%2?(j===0?(p[(n-1)/2]-1)/2:p[(n-1)/2+j]):p[n/2+j]);
 }
 function blueOK(a,b){let p=blueToken(pol[a]),q=blueToken(pol[b]),d=q.map((x,i)=>x-p[i]);
 if(d.every(x=>!x))return n%2===0;
 const t=d.map((v,i)=>v?i:-1).filter(i=>i!==-1);return t.length===2&&t[1]-t[0]===1&&Math.abs(d[t[0]])===1&&d[t[0]]===-d[t[1]];}
 const groups=new Map(),edgesB={},sc=new Set(),blueAllowed=new Set();let loop=0,blueZero=0,blueAnchor=0;
 for(let x=0;x<N;x++){
  if(n>=8&&x!==refl(x))continue;const r=voltage(x);if(r.reduce((a,b)=>a+b,0))throw Error('divergence');
  const rr=voltage(refl(x));if(r.some((v,i)=>v!==-rr[n-1-i]))throw Error('reflection');
  if(x===refl(x)){sc.add(cls[x]);if(csg(r)>0){const i=cls[x],j=cls[x^full];if(!blueOK(i,j))throw Error('blue rule'); if(blueToken(pol[i]).join()===blueToken(pol[j]).join())blueZero++;}}
  if(csg(r)<0)continue;
  const y=x^full,s=r.join(','),a=cls[x],b=cls[y];if(!scoreOK(a,b))throw Error('score rule');
  const A=groups.get(s)||[];A.push([x,a,b,x===refl(x)]);groups.set(s,A);
  if(a===b)loop++;
 }
 let data=[],splitSectors=0, examples=[], anchored=0,hist={},blueSectorHist={},pairCandidate=null,aligned=0;
 for(const [s,g] of groups){
  hist[g.length]=(hist[g.length]||0)+1;
  const U=g.filter(x=>x[3]);if(U.length)blueSectorHist[U.length]=(blueSectorHist[U.length]||0)+1;
  if(g.length===1){anchored++;if(U.length)blueAnchor++;}
  if(U.length===1)aligned++;
  if(U.length>1)data.push(U);if(new Set(U.map(A=>A[1])).size>=2 && new Set(U.map(A=>A[2])).size>=2){
   splitSectors++;if(examples.length<1)outer:for(const A of U)for(const B of U)if(A[1]!==B[1]&&A[2]!==B[2]){examples.push({s,A,B,least:[C[A[1]],C[A[2]],C[B[1]],C[B[2]]],sc:[score[A[1]],score[A[2]],score[B[1]],score[B[2]]]});break outer;}
 }
 }
 for(let a of sc)for(let b of sc)if(b>=a&&blueOK(a,b))blueAllowed.add(a+','+b);
 const i0=cls[0],i1=cls[1],i2=cls[2],i4=cls[4];
 return {P,data,n,m,N,splitSectors,examples,anchored,hist,blueSectorHist,blueAnchor,blueForcedByColor:aligned,loop,blueZero,blueAllowed:blueAllowed.size,
 ...(n===5?{rewire:[[i0,i2],[i1,i4],[i0,i4],[i1,i2]].map(([a,b])=>({a,b,scores:[score[a],score[b]],scoreOK:scoreOK(a,b),blueOK:blueOK(a,b)})),pairCandidate}:{} )};
}

function probes(n){
 const d=audit(n),p=d.P,M=(1<<d.m)-1;
 const tests=[], tri=[];
 for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)if(p[i].some(v=>p[j].includes(v)))tests.push([i,j]);
 for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)for(let k=j+1;k<p.length;k++){
  if(p[i][0]===p[j][0]&&p[i][1]===p[k][0]&&p[j][1]===p[k][1])tri.push([i,j,k]);
 }
 const conflicts=[];
 for(const U of d.data)for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)if(U[i][1]!==U[j][1]&&U[i][2]!==U[j][2])conflicts.push([U[i][0],U[j][0]]);
 const diffs=[...new Set(conflicts.map(([x,y])=>Math.min(x^y,M^(x^y))))];
 const a=diffs.map(delta=>tests.map(([i,j],t)=>((delta>>i)^(delta>>j))&1?t:-1).filter(t=>t>=0));
 const cyc=(x,[i,j,k])=>(x>>i&1)===(x>>k&1)&&(x>>i&1)!==(x>>j&1);
 const residual=conflicts.filter(([x,y])=>tri.every(t=>cyc(x,t)===cyc(y,t)));
 const cover=tests.map((_,t)=>a.reduce((bits,L,i)=>L.includes(t)?bits|(1n<<BigInt(i)):bits,0n));
 const all=(1n<<BigInt(a.length))-1n;
 let best=Array.from({length:tests.length},(_,i)=>i);
 function pop(b){let k=0; const s=b.toString(16); for(let j=0;j<s.length;j++)k+=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4][parseInt(s[j],16)]; return k;}
 let u=all,g=[];
 while(u){let k=0,sz=0;for(let t=0;t<cover.length;t++){const s=pop(cover[t]&u);if(s>sz){sz=s;k=t;}}if(!sz)throw Error('indistinguishable');g.push(k);u&=~cover[k];}
 best=g;
 const seen=new Map(); let visits=0, capped=false;
 function rec(u,q){if(!u){if(q.length<best.length)best=q;return;}if(q.length>=best.length-1)return;
  if(++visits>250000){capped=true;return;}
  const old=seen.get(u);if(old!==undefined&&old<=q.length)return;seen.set(u,q.length);
  let v=0;for(let t=0;t<cover.length;t++)v=Math.max(v,pop(cover[t]&u));
  if(q.length+Math.ceil(pop(u)/v)>=best.length)return;
  let c=null; for(let j=0;j<a.length;j++)if(u>>BigInt(j)&1n)if(c===null||a[j].length<c.length)c=a[j];
  c=c.map(t=>[t,pop(cover[t]&u)]).sort((a,b)=>b[1]-a[1]); for(const [t] of c)rec(u&~cover[t],[...q,t]);
 }
 if(n<=8)rec(all,[]);
 return {n,conflicts:conflicts.length,tri:tri.length,remainingAfterAllTriangles:residual.length,triangleBlindWitness:residual[0]??null,panel:best.map(t=>tests[t].map(i=>p[i])),certifiedMinimum:n<=8&&!capped,distinctObligations:diffs.length,visits};
}

function verifyCycles(n){
 const P=[],edge=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){edge[i][j]=edge[j][i]=P.length;P.push([i,j]);}
 const N=1<<P.length,perms=[[0,1,2],[0,1,2,3],[0,1,3,2],[0,2,1,3]],cy=[];
 function append(a,c){
 let mask=0,match=0;
 for(let i=0;i<c.length;i++){const s=a[c[i]],t=a[c[(i+1)%c.length]],b=edge[s][t];if(b<0)return;mask|=1<<b;if(s<t)match|=1<<b;}
 if(c.length===4&&(edge[a[c[0]]][a[c[2]]]>=0||edge[a[c[1]]][a[c[3]]]>=0))return;
 cy.push([mask,match,c.length]);
 }
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){append([a,b,c],perms[0]);for(let d=c+1;d<n;d++)for(let i=1;i<=3;i++)append([a,b,c,d],perms[i]);}
 const choose=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
 if(cy.filter(c=>c[2]===3).length!==choose(n-2,3)||cy.filter(c=>c[2]===4).length!==choose(n-3,2))throw Error('templates');
 const parent=Int32Array.from({length:N},(_,i)=>i);
 function root(i){while(i!==parent[i])i=parent[i]=parent[parent[i]];return i;}
 let s=new Map(),count=new Map(),deg=Array(n).fill(0);
 for(const [i,j] of P){deg[i]++;deg[j]++;}
 for(let x=0;x<N;x++)for(const [mask,match] of cy)if((x&mask)===match)parent[root(x^mask)]=root(x);
 for(let x=0;x<N;x++){let r=deg.map(a=>-a);for(let i=0;i<P.length;i++)r[P[i][x>>i&1?0:1]]+=2;let k=r.join(',');
 const f=root(x),g=s.get(k);if(g!==undefined&&g!==f)throw Error('disconnected');s.set(k,f);count.set(f,(count.get(f)||0)+1);}
 if(s.size!==count.size)throw Error('bad mixed sector');
 let factorial=[1];for(let i=1;i<=n;i++)factorial.push(factorial.at(-1)*i);
 let acyclic=0;for(let k=0;k<=n/2;k++)acyclic+=(-1)**k*choose(n-k,k)*factorial[n-k];
 if([...count.values()].filter(k=>k===1).length!==acyclic)throw Error('anchors');
 return {n,triangleMoves:cy.filter(c=>c[2]===3).length,squareMoves:cy.filter(c=>c[2]===4).length,anchoredLines:acyclic/2};
}

const expected=[0,0,0,2,5,6];
const result=[3,4,5,6,7,8].map(n=>{
 const p=probes(n);
 if(!p.certifiedMinimum||p.panel.length!==expected[n-3])throw Error('panel minimum');
 return {n,moves:n<=7?verifyCycles(n):null,measure:p};
});
console.log(JSON.stringify(result,null,2));
