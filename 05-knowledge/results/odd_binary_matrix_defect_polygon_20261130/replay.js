const assert=require('node:assert/strict');
function pairs(n){return Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat()}
function ht(a){const n=a.length,N=1<<n, d=new Uint32Array(N*n);
for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
for(let s=1;s<N;s++)for(let i=0;i<n;i++)if((s>>i&1)&&d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(a[i]>>j&1))d[(s|1<<j)*n+j]+=d[s*n+i];
return d.slice((N-1)*n).reduce((s,x)=>s+x,0)}
function board(n,ps,k){const a=new Array(n).fill(0);ps.forEach(([i,j],b)=>{if(k>>b&1)a[i]|=1<<j;else a[j]|=1<<i});return a}

function kernel(a){const n=a.length,N=1<<n; let ds=new Uint32Array(N*n), es=new Uint32Array(N*n);
for(let i=0;i<n;i++)ds[(1<<i)*n+i]=es[(1<<i)*n+i]=1;
for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1)){
if(a[i]>>j&1)ds[(s|1<<j)*n+j]+=ds[s*n+i];
if(a[j]>>i&1)es[(s|1<<j)*n+j]+=es[s*n+i];}
const u=es.slice((N-1)*n),v=ds.slice((N-1)*n),M=Array.from({length:n},()=>Array(n).fill(0));
for(let s=1;s<N-1;s++)for(let i=0;i<n;i++)if(ds[s*n+i])for(let j=0;j<n;j++)M[i][j]+=ds[s*n+i]*es[((N-1)^s)*n+j];
const w=M.map(row=>row.reduce((x,y,j)=>x|((y&1)<<j),0));return {u,v,M,w};
}
function count({u,v,M},a,b){let h=0,n=u.length;for(let i=0;i<n;i++){if(a>>i&1)h+=u[i];if(b>>i&1){h+=v[i];for(let j=0;j<n;j++)if(a>>j&1)h+=M[i][j]}}return h}
function bits(x){let k=0;while(x){x&=x-1;k++}return k}

// Defect polygons represented by parity counts per vertex subset.
function polygon(a){const n=a.length,N=1<<n, w=new Int8Array(N);
for(let s=1;s<N;s++){const root=31-Math.clz32(s&-s),t=s^(1<<root),l=bits(s);if(l<2)continue;
if(l===2){const j=31-Math.clz32(t);w[s]=(a[root]>>j&1)+(a[j]>>root&1)-1;continue;}
function visit(rem,seq){if(rem){for(let i=0;i<n;i++)if(rem>>i&1)visit(rem^(1<<i),[...seq,i]);return;}
if(seq[1]>seq.at(-1))return;
let f=1,r=1,g=1,h=1;
for(let k=0;k<l;k++){const i=seq[k],j=seq[(k+1)%l],x=a[i]>>j&1,y=a[j]>>i&1; f*=x;r*=y;g*=1-x;h*=1-y;}w[s]+=f+r+(l%2?1:-1)*(g+h);}
visit(t,[root]);}
const Z=new Int32Array(N);Z[0]=1;for(let s=1;s<N;s++){const b=s&-s;Z[s]=Z[s^b];for(let t=s;t;t=(t-1)&s)if(t&b)Z[s]+=w[t]*Z[s^t];}return Z[N-1];}
let tested=0;
for(let n=1;n<=4;n++){const p=pairs(n);for(let word=0;word<4**p.length;word++){
const a=new Array(n).fill(0);p.forEach(([i,j],k)=>{if(word>>(2*k)&1)a[i]|=1<<j;if(word>>(2*k+1)&1)a[j]|=1<<i});
assert.equal(polygon(a),ht(a));tested++;}}
function lift(c,ao,bi){return c.map((r,i)=>r|((bi>>i&1)<<c.length)).concat(ao)}
function pathParity(core,i,j){let n=core.length,total=0;function visit(v,seen){if(v===j){total^=1;return;}for(let t=0;t<n;t++)if(!(seen>>t&1)&&(core[v]>>t&1))visit(t,seen|1<<t);}visit(i,1<<i);return total;}
let fibres=0;
for(let m=1;m<=4;m++)for(let w=0;w<2**pairs(m).length;w++){
const core=board(m,pairs(m),w), K=kernel(core);
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
assert.equal(K.M[i][j]%2,K.M[j][i]%2);assert.equal(K.M[i][j]%2,pathParity(core,i,j)^pathParity(core,j,i));}
for(let d=0;d<2**m;d++)for(let a=0;a<2**m;a++){const b=((1<<m)-1)^a^d,
h=ht(lift(core,a,b)), f=(1+K.v.reduce((t,y,j)=>t+y*(d>>j&1),0)+K.w.reduce((t,row,i)=>t+(a>>i&1)*bits(row&d),0))%2;
assert.equal(h,count(K,a,b));assert.equal(h%2,f);fibres++;}}
console.log('exact-signed-polygon graphs '+tested+'; star choices '+fibres);
const core=[0,1,3,7,15], T=kernel(core), four=[[0,0],[1,0],[0,1],[1,1]];
const grid=four.map(([a,b])=>four.map(([c,d])=>count(T,24|a|c<<2,2|b|d<<2)));
assert.deepEqual(grid,[[7,8,10,11],[8,9,11,12],[20,23,23,26],[21,24,24,27]]);
console.log('two-contact trap '+JSON.stringify(grid));
for(let m=1;m<=4;m++)for(let k=0;k<2**pairs(m).length;k++){
const B=board(m,pairs(m),k);
const C=[4,1,2].map(r=>r|(((1<<m)-1)<<3)).concat(B.map(r=>r<<3));
for(let a=0;a<2**m;a++){const b=((1<<m)-1)^a;
const K=kernel(B), s=K.u.reduce((sum,x,i)=>sum+x*(a>>i&1),0);
assert.equal(ht(lift(C,a<<3,1|(b<<3))),3*ht(lift(B,a,b))-2*s);}}
console.log('lift 3H-2s checked for all labelled base tournaments through order 5');
for(let n=2;n<=6;n++){const ps=pairs(n).slice(1),res={};let odd=0;const dual=[];
for(let k=0;k<2**ps.length;k++){const a=board(n,ps,k), M=ht(a);a[0]|=2;const F=ht(a);a[0]^=2;a[1]|=1;const R=ht(a);a[0]|=2;const D=F+R-M;assert.equal(F%2,1);assert.equal(R%2,1);odd+=M%2;
if(M===7&&D===21&&!dual.length)dual.push({a,M,D,F,R});
for(const [h,f] of [[M,'missing'],[D,'double']])if(h===7||h===21){const t=res[h+' '+f]??={n:0,exits:new Set()};t.n++; t.exits.add([Math.min(F,R),Math.max(F,R)].join('/'));if(!t.ex)t.ex={a:[...a],M,D,F,R}}} 
console.log(n,odd,JSON.stringify(res,(k,v)=>v instanceof Set?[...v].sort():v),JSON.stringify(dual));}
