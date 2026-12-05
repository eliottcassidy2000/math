
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+1+k])).flat();
const permutations=a=>a.length===0?[[]]:a.flatMap((x,i)=>permutations(a.slice(0,i).concat(a.slice(i+1))).map(y=>[x,...y]));
function scan(n){
 const es=pairs(n), edges=es.length, all=(1<<edges)-1, outside=Array.from({length:n-1},(_,i)=>i+1), pi=Array.from({length:n},()=>[]);
 for(let j=0;j<edges;j++){const [a,b]=es[j];pi[a][b]=pi[b][a]=1<<j;}
 const P=Array.from({length:all+1},()=>new Uint16Array(n+1));
 for(const p of permutations(outside))for(let g=1;g<1<<n;g++){
  let a=0,b=0,k=0;
  const add=(x,y)=>{if(x<y)a|=pi[x][y];else b|=pi[x][y];};
  for(let j=0;j<n;j++)if((g>>j)&1){k++;if(j)add(p[j-1],0);if(j<n-1)add(0,p[j]);}else if(j>0&&j<n-1)add(p[j-1],p[j]);
  if(a&b)continue;
  const free=all^(a|b);
  for(let h=free;;h=(h-1)&free){P[a|h][k]++;if(!h)break;}
 }
 const key=P.map(p=>p.join(","));
 const shapeDiff=(a,b)=>Array.from(a,(v,i)=>b[i]-v);
 const esO=es.flatMap(([a,b],j)=>a===0?[]:[j]);
 const results=[];
 for(let m=0;m<=all;m++)for(const a of esO){const x=m^(1<<a);if(key[m]!==key[x])continue;
  for(const b of esO){if(a===b)continue;const y=m^(1<<b),z=x^(1<<b),d=shapeDiff(P[x],P[z]);if(d[1]!==2||d.some((v,i)=>i!==1&&v))continue;
  const bad=shapeDiff(P[m],P[y]);if(bad[1]===2&&bad.every((v,i)=>i===1||v===0))continue;
  results.push({m,a:es[a],b:es[b],pre:Array.from(P[m]),bad,d,y:Array.from(P[y]),z:Array.from(P[z]),x});
 }}
 return {P,results,es,key};
}

function splitProfile(m,vflip=-1){
 const es=pairs(6),A=Array.from({length:6},()=>Array(6).fill(false));
 es.forEach(([i,j],k)=>{A[i][j]=!!(m&(1<<k));A[j][i]=!A[i][j];});
 if(vflip>0){A[0][vflip]=!A[0][vflip];A[vflip][0]=!A[vflip][0];}
 const mat=new Int32Array(64);
 const types=[[],[6],[7],[6,7]];
 const arc=(a,b)=>{
   if(a<6&&b<6)return A[a][b];
   if(a>=6&&b>=6)return a===6&&b===7;
   if(a===0)return b===7;
   if(b===0)return a===6;
   if(a>=6)return !!(m&(1<<es.findIndex(([i,j])=>i===0&&j===b)));
   return !(m&(1<<es.findIndex(([i,j])=>i===0&&j===a)));
 };
 for(const p of permutations([0,1,2,3,4,5])){
   let W=new Int32Array(64);W[0]=1;
   for(let g=0;g<=6;g++){
    const Z=new Int32Array(64);
    for(let j=0;j<4;j++){
     const t=[...(g>0?[p[g-1]]:[]),...types[j],...(g<6?[p[g]]:[])];
     if(t.slice(1).some((v,k)=>!arc(t[k],v)))continue;
     const d=(j&1)+8*((j>>1)&1);
     for(let i=0;i<64-d;i++)Z[i+d]+=W[i];
    }
    W=Z;
   }
   for(let i=0;i<64;i++)mat[i]+=W[i];
 }
 return [...mat];
}
function onto(k){
 const a=Array(8).fill(0n);a[0]=1n;
 for(let u=0;u<k;u++) for(let j=7;j>=0;j--)a[j]=BigInt(j)*(a[j]+(a[j-1]||0n));
 return a;
}
function calc(mat,L,R){
 const a=onto(L),b=onto(R);
 return mat.reduce((s,x,i)=>s+BigInt(x)*a[i%8]*b[i>>3],0n);
}
function assert(c,m){if(!c)throw Error(m);}
const {P,es}=scan(6), a=es.findIndex(x=>x.join()==="2,3"),b=es.findIndex(x=>x.join()==="4,5");
const m=1336,x=m^(1<<a),y=m^(1<<b),z=x^(1<<b);
const result=[m,x,y,z].map(i=>Array.from(P[i]).slice(1,4).join());
assert(result.join(';')==='43,45,12;43,45,12;43,44,12;45,45,12','marked integer coefficients');
const outside=es.flatMap(([i,j],k)=>i>0?[[i,j,Array.from(P[m^(1<<k)],(v,t)=>v-P[m][t]).slice(1,4)]]:[]);
const B0=splitProfile(m),D=Array.from({length:5},(_,i)=>splitProfile(m,i+1).map((v,j)=>v-B0[j]));
for(let k=4;k<=34;k++)for(let l=0;l<k;l++)for(const mat of D)assert(calc(mat,l,k-l-1)!==2n,'small mixed reversal');
function periodic(M){
 const mod=x=>((x%M)+M)%M;
 let history=[],a=[1,0,0,0,0,0,0,0],id=new Map,lo,per;
 for(let k=0;;k++){const key=a.join();if(id.has(key)){lo=id.get(key);per=k-lo;break;}id.set(key,k);history.push(a);a=a.map((d,j)=>mod(j*(d+(a[j-1]||0))));}
 const vals=k=>history[k<lo?k:lo+(k-lo)%per],pending=[];
 for(let k=2*lo+per;k<2*lo+2*per;k++){
  for(let l=0;l<=k;l++){
   const U=vals(l),V=vals(k-l);
   for(let e=0;e<5;e++)if(mod(D[e].reduce((v,z,i)=>v+z*U[i%8]*V[i>>3],0))===2)pending.push([(k+1)%per,l,e+1]);
  }
 }
 return {M,lo,per,pending};
}
const q=[periodic(5040),periodic(10080)];
assert(JSON.stringify(q[0].pending)==='[[3,0,1]]'&&!q[1].pending.length,'periodic mixed reversal');
function board(m,n){let A=Array.from({length:n},()=>Array(n).fill(false));pairs(n).forEach(([i,j],k)=>{A[i][j]=!!(m&(1<<k));A[j][i]=!A[i][j];});return A;}
function paths(A){const n=A.length,full=(1<<n)-1,d=new Float64Array((1<<n)*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<full;s++)for(let p=0;p<n;p++)if(d[s*n+p])for(let q=0;q<n;q++)if(!(s>>q&1)&&A[p][q])d[(s|(1<<q))*n+q]+=d[s*n+p];return d.slice(full*n).reduce((a,b)=>a+b);}
const anchor=board(129171576,8);
const anch=Array.from({length:3},(_,i)=>paths(anchor.slice(0,i+6).map(row=>row.slice(0,i+6))));
assert(anch.join()==='23,37,63','anchor board');
console.log({markedSquare:result,outside,periods:q,anchorMarch:anch});
