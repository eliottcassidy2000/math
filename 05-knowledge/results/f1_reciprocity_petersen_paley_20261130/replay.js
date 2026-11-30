const assert=require('node:assert/strict');
const R=new Set([1,3,4,5,9]), arrow=(x,y)=>R.has((y-x+11)%11);
const full=Array.from({length:11},(_,i)=>i), sites=full.slice(1);
function rows(V){return V.map(x=>V.reduce((m,y,j)=>m|((arrow(x,y)?1:0)<<j),0));}
function count(A){let n=A.length,F=1<<n,D=new Int32Array(n*F);
for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let s=1;s<F;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let k=A[i]&~s;k;k&=k-1){let j=31-Math.clz32(k&-k);D[(s|1<<j)*n+j]+=D[s*n+i];}
return D.slice((F-1)*n).reduce((a,b)=>a+b,0);}
const G=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>(1<<i)|(1<<(i+j+1)))).flat();
const id=(a,b)=>G.indexOf((1<<a)|(1<<b));
const N=G.map(v=>G.map((w,i)=>[w,i]).filter(([w])=>!(v&w)).map(([,i])=>i));
const edges=N.flatMap((ns,v)=>ns.filter(u=>u>v).map(u=>[v,u]));
const ar=rows(full);
function wedges(A, rev=0){let w=0,z=0,fix=[],needed=[];
let B=Array(10).fill(0);
for(let i=0;i<edges.length;i++){let [x,y]=edges[i];if(!!(ar[A[x]]>>A[y]&1)===!!(rev>>i&1))[x,y]=[y,x];B[x]|=1<<y;}
for(let v=0;v<10;v++)for(let x of N[v])if(B[x]>>v&1)for(let y of N[v])if(B[v]>>y&1){
w++;const f=[A[y],A[x]];needed.push(f);if(ar[f[0]]>>f[1]&1)z++;else fix.push(f);
}
return {w,z,fix,needed};}
const canonical=A=> A[id(2,3)]<A[id(2,4)]&&A[id(2,3)]<A[id(3,4)]&&A[id(0,4)]<A[id(1,4)]&&A[id(0,2)]<A[id(0,3)];
const hist={},rep=[],near={};
const local={};
function status(A){
 const forced=Array.from({length:10},()=>Array(10).fill(-1));let bad=0;
 for(let v=0;v<10;v++){let ns=N[v].map(u=>[u,N[v].reduce((d,w)=>d+(ar[A[u]]>>A[w]&1),0)]);
 if(ns.every(([,x])=>x===1)){bad++;continue;}
 for(let [u,x] of ns)if(x!==1)forced[v][u]=x===2?1:0;
 }
 let conflicts=0,free=0;
 for(let [u,v] of edges)if(forced[u][v]===-1&&forced[v][u]===-1)free++;else if(forced[u][v]===forced[v][u])conflicts++;
 return [bad,conflicts,free,forced];
}
const comp={}, nearMarked=[], cubed=[];
function frozenComplement(A){
  const [b,c,f,forced]=status(A);if(b||c)return;
  let a=rows(sites),dist=0,free=[];
  for(let [x,y] of edges){
    let v=forced[x][y], w=forced[y][x],p=A[x],q=A[y];
    if(v===-1&&w===-1){free.push([p,q]);continue;}
    let out=v!==-1?v:1-w;
    if(out!==+(arrow(p,q))){a[p-1]^=1<<(q-1);a[q-1]^=1<<(p-1);dist++;}
  }
  const counts=[];
  for(let m=0;m<2**free.length;m++){let g=a.slice();
  for(let i=0;i<free.length;i++)if(m>>i&1){let [p,q]=free[i];g[p-1]^=1<<(q-1);g[q-1]^=1<<(p-1);}
  counts.push(count(g));}
  const k=dist+'/'+f;comp[k]=(comp[k]||0)+1;
  if(!cubed.length||dist<=Math.min(...cubed.map(t=>t.dist)))cubed.push({A:A.slice(),dist,free,counts});
  for(let m=0;m<counts.length;m++)for(let i=0;i<free.length;i++)if(!(m>>i&1)&&Math.abs(counts[m]-counts[m|1<<i])===2)nearMarked.push({A:A.slice(),dist,pair:free[i],H:[counts[m],counts[m|1<<i]]});
}
const edgeId=(v,w)=>edges.findIndex(([x,y])=>Math.min(v,w)===x&&Math.max(v,w)===y);
const L=N.map((ns,v)=>ns.map(w=>edgeId(v,w)));
const E=edges.map(([i,j],k)=>[i,j,1<<L[i].indexOf(k),1<<L[j].indexOf(k)]);
const all=[];for(let x=0;x<15;x++)for(let y=x+1;y<15;y++){all.push([x,y]);for(let z=y+1;z<15;z++)all.push([x,y,z]);}
const q2={};
function short(A){
const b=N.map((ns,v)=>ns.reduce((r,w,i)=>r|((ar[A[v]]>>A[w]&1)<<i),0));
const u=N.map((ns,v)=>Array.from({length:8},(_,o)=>{
 if(o===0||o===7)return 64;
 let fail=0;for(let i=0;i<3;i++)if(!(o>>i&1))for(let j=0;j<3;j++)if(o>>j&1)fail+=!(ar[A[ns[j]]]>>A[ns[i]]&1);
 return fail;
}));
for(const es of all){
 for(let e of es){let [i,j,x,y]=E[e];b[i]^=x;b[j]^=y;}
 let f=0;for(let i=0;i<10&&f<=4-es.length;i++)f+=u[i][b[i]];
 let d=f+es.length;if(d<=4){q2[es.length+'/'+d]=(q2[es.length+'/'+d]||0)+1;}
 for(let e of es){let [i,j,x,y]=E[e];b[i]^=x;b[j]^=y;}
}
}
let A=sites.slice(), n=0;
function visit(k){if(k===10){if(!canonical(A))return;n++;short(A);frozenComplement(A);let {w,z,fix,needed}=wedges(A),s=w+'/'+z;hist[s]=(hist[s]||0)+1;
if(w===20&&z===16)rep.push({A:A.slice(),fix,needed});
for(let c=-1;c<15;c++){let {w:W,z:Z}=c<0?{w,z}:wedges(A,1<<c);
const dist=(c<0?0:1)+20-Z;if(W===20&&dist<=4){let key=c<0?'frozen':'oneMarked';let t=near[key]??={};t[dist]=(t[dist]||0)+1;}}
return;}
for(let j=k;j<10;j++){[A[k],A[j]]=[A[j],A[k]];visit(k+1);[A[k],A[j]]=[A[j],A[k]];}}
visit(1);
assert.equal(n,30240);
assert.equal(rep.length,20);
assert.equal(Math.max(...Object.keys(hist).map(x=>+x.split('/')[1])),16);
function pq(x,y){return [Math.min(x,y),Math.max(x,y)].join('/');}
function support(A){return edges.map(([i,j])=>pq(A[i],A[j])).sort().join(',');}
const supports=new Set(rep.map(t=>support(t.A)));
const orb={};
for(let {A} of rep){
let a=sites.map(m=>support(A.map(x=>x*m%11))).sort()[0];orb[a]=(orb[a]||0)+1;
}
let repairs=new Map(), moves=[];
const an=rows(sites);
const flip=(a,x,y)=>{a[x-1]^=1<<(y-1);a[y-1]^=1<<(x-1);};
for(const {A,fix,needed} of rep){let a=an.slice();
for(let [x,y] of fix)flip(a,x,y);
let h=count(a);repairs.set(h,(repairs.get(h)||0)+1);
const forbidden=new Set(edges.map(([i,j])=>pq(A[i],A[j])).concat(needed.map(([x,y])=>pq(x,y))));
for(let x=1;x<=10;x++)for(let y=x+1;y<=10;y++)if(!forbidden.has(pq(x,y))){
flip(a,x,y);let hh=count(a);if(Math.abs(h-hh)===2)moves.push({A,fix,pair:[x,y],h,hh});flip(a,x,y);
}}
console.log({q2,comp,nearMarked,cubed:cubed.slice(0,3),supports:supports.size,marked20:hist['20/15'],near,extremeOrbits:Object.values(orb),best:[rep[0].A,rep[0].fix],repairs:[...repairs],plus2:moves.length,example:moves[0]});
for(let j=0;j<5;j++)for(let s of [1,2]){
  const p=Array.from({length:5},(_,i)=>3**i%11), v=p.concat(p.map(x=>11-x));
  let N=Array.from({length:10},(_,i)=>{
    let k=i%5,t=i<5?s:3-s;
    return [i-k+(k+t)%5,i-k+(k+5-t)%5,i<5?5+(k+j)%5:(k+5-j)%5];
  });
  let w=0,z=0;for(let i=0;i<10;i++)for(let a of N[i])if(arrow(v[a],v[i]))for(let b of N[i])if(arrow(v[i],v[b])){w++;z+=arrow(v[b],v[a]);}
  console.log('equivariant',s,j,w,z);
}
console.log('P3 / punctured P11 / P11:',count(rows([1,2,3])),count(rows(sites)),count(rows(full)));

for(const k of Object.keys(q2))assert.equal(k,'2/4');
assert.equal(near.oneMarked,undefined);
assert.equal(near.frozen[4],20);
assert.equal(Object.keys(near.frozen).length,1);
assert.equal(comp['5/0'],2);assert.equal(comp['7/2'],10);assert.equal(comp['7/3'],10);
assert.equal(nearMarked.length,0);assert.equal(moves.length,0);
function c4(V,rooted){const r={};for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)for(let k=j+1;k<V.length;k++)for(let l=k+1;l<V.length;l++){if(rooted&&i!==0)continue;
const w=[V[i],V[j],V[k],V[l]], d=w.map(x=>w.reduce((n,y)=>n+arrow(x,y),0)).sort().join('');r[d]=(r[d]||0)+1;}
return ['0123','1113','0222','1122'].map(k=>r[k]);}
assert.equal(c4(full,true).join(), '20,20,20,60');
assert.equal(c4(sites,false).join(), '35,35,35,105');
const pp=[1,3,9,5,4], nn=pp.map(x=>11-x);
let preferred=[];
for(let s of [1,2])for(let j=0;j<5;j++){
 const A=G.map(g=>{for(let i=0;i<5;i++){
  let x=1<<((i+4)%5)|1<<((i+1)%5),y=1<<((i+3)%5)|1<<((i+2)%5);
  if(g===x)return s===1?pp[i]:nn[(i+j)%5];if(g===y)return s===2?pp[i]:nn[(i+j)%5];
 }});
 let cyc=0;
 for(let x=0;x<5;x++)for(let y=x+1;y<5;y++)for(let z=y+1;z<5;z++){
  const w=[A[id(x,y)],A[id(x,z)],A[id(y,z)]];
  if(count(rows(w))===3){cyc++;assert.equal(count(rows([0,...w])),5);}
 }
 if(wedges(A).z===15&&cyc)preferred.push([s,j,cyc]);
}
assert.equal(JSON.stringify(preferred),'[[1,2,5],[2,3,5]]');
console.log('preferred charts, cyclic three-subsets:',preferred);
function isPrime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>1;}
function leg(a,p){return power(a,(p-1)/2,p)===1;}
function power(a,k,p){let r=1;a%=p;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1;}return r;}
const primes=[];
for(let i=0;i<=10;i++){for(let p=(primes.at(-1)??-1)+4;;p+=4)if(isPrime(p)&&primes.every((q,j)=>leg(q,p)===arrow(j,i))){primes.push(p);break;}}
console.log(primes);
function primeRows(P){return P.map(p=>P.reduce((m,q,j)=>m|((q!==p&&leg(p,q)?1:0)<<j),0));}
const P=[3,5,7,11], Mixed=primeRows(P);
console.log(Mixed,count(Mixed),[0,2,3].map(j=>[0,1].map(x=>{let B=Mixed.slice();if(x)B[1]^=1<<j;else B[j]^=2;return count(B)})));
console.log(primeRows([3,7,11,19]),count(primeRows([3,7,11,19])));

assert.equal(primes.join(), '3,11,19,59,83,107,1459,3259,11587,14831,20347');
assert.equal(count(Mixed),2);
