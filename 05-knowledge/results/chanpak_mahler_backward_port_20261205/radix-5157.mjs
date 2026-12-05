
const P=[116,101,248,163,42,64,152,51], G=[42,32,27,2,43,12,63];
const bank=[G,[126,28,8,16,36,78,30],[126,12,8,16,38,78,30],[78,68,72,82,103,79,0],[70,68,72,83,103,79,0],[106,108,105,112,103,64,0],[126,124,40,48,36,64,28],[126,84,88,82,96,78,0]];
function prep(A){
 const n=A.length,size=1<<n,U=size-1,rev=A.map((_,i)=>A.reduce((z,v,j)=>z|((v>>i&1)<<j),0));
 function dp(B){const z=Array.from({length:size},()=>new Int32Array(n));
 for(let i=0;i<n;i++)z[1<<i][i]=1;
 for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(z[s][i]){let v=B[i]&~s;while(v){let a=v&-v;v^=a;z[s|a][31-Math.clz32(a)]+=z[s][i];}}
 return z;}
 const E=dp(A),S=dp(rev),h=E.map((x,i)=>i?x.reduce((a,b)=>a+b):1);
 const w=Array(size).fill(0);for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){w[s]+=h[t]*h[s^t];if(!t)break;}
 const D=A.map((_,i)=>E.reduce((s,r,j)=>s+r[i]*w[U^j],0));
 return {D,h:h[U],q2:w[U],q3:h.reduce((s,x,i)=>s+x*w[U^i],0),row(x){
 const N=new Float64Array(9),M=new Float64Array(9);
 const F=E.map((z)=>z.reduce((s,v,i)=>s+((x>>i&1)?0:v),0));const L=S.map((z)=>z.reduce((s,v,i)=>s+((x>>i&1)?v:0),0));
 for(let i=0;i<=U;i++){const e=i?[0,F[i],h[i]-F[i]]:[1,0,0];let t=U^i;for(let o=t;;o=(o-1)&t){
 const f=o?[0,L[o],h[o]-L[o]]:[1,0,0],r=t^o;
 for(let j=0;j<3;j++)for(let k=0;k<3;k++)if(e[j]&&f[k]){const a=e[j]*f[k];M[3*j+k]+=a*h[r];if(!r)N[3*j+k]+=a;}
 if(!o)break;
 }}
 return [N,M];}};
}
function mul(A,B){let C=new Float64Array(9);for(let i=0;i<9;i++)if(A[i])for(let j=0;j<9;j++)if(B[j])C[3*(j>=3?j/3|0:i/3|0)+(i%3||j%3)]+=A[i]*B[j];return C;}
const base=[[88,33,3,6,14,29,62],[104,33,3,6,15,28,62],[114,40,3,5,14,28,62],[98,68,1,7,15,30,60],[104,69,1,6,15,30,60],[80,73,3,5,14,31,60],[82,72,3,5,14,31,60],[104,73,3,4,15,30,60],[88,81,3,6,12,31,60],[96,85,1,7,13,30,60],[104,89,3,4,13,30,60],[106,88,3,4,13,30,60]], bank8=base.flatMap(B=>[[254,...B.map(r=>r*2)],[...B.map(r=>r|128),0]]);
const ps=prep(P).row(130), blocks8=bank8.map(prep);
const nm=z=>z.map(a=>a.map(v=>v%3)), key=z=>z.flatMap(a=>[...a]).join(''), comp=(z,w)=>nm([mul(z[0],w[0]),mul(z[1],w[1])]);
const all8=blocks8.flatMap((b,t)=>{let vals=Array.from({length:256},(_,x)=>b.D.reduce((s,v,i)=>s+(x>>i&1)*v,0));return vals.map((v,x)=>({t,x,mat:b.row(x),D:[...new Set(vals.map(y=>v-y))]}));});
const MS=[...new Map(all8.map(a=>[key(nm(a.mat)),nm(a.mat)])).values()];
function H([N,M]){return N[3]+N[4]+N[6]+N[7]+N[1]+N[4]+M[0]+2*M[1]+M[3]+2*M[4];}

const sh=Array.from({length:5157},()=>[0,0,0]);const absolute=new Set(), RSet=[-1,0,1];const heights=RSet.map(()=>new Set());
const pk=[130,9].map(m=>prep(P).row(m));
const keyfull=z=>z.flatMap(a=>[...a]).join(',');
for(let t=0;t<24;t++){const b=blocks8[t];const vals=Array.from({length:256},(_,x)=>b.D.reduce((s,v,i)=>s+(x>>i&1)*v,0));
 for(let x=0;x<256;x++){const s=new Set(),ss=new Set(),ds=new Set();for(let y=0;y<256;y++){
 const d=vals[x]-vals[y];ds.add(d);absolute.add(d);if(Math.abs(d)>44439)continue;
 const v=(d%5157+5157)%5157;sh[v][0]++;s.add(v);
 let n=x^y,c=0;for(;n;n&=n-1)c++;
 if(c<=5)ss.add(v);
 }for(const v of s)sh[v][1]++;for(const v of ss)sh[v][2]++;
 const a=all8[t*256+x].mat;const hh=pk.map(p=>H([mul(p[0],a[0]),mul(p[1],a[1])]));
 for(let i=0;i<RSet.length;i++)if(ds.has(RSet[i]))for(const h of hh)heights[i].add(h);
 }}
let r=0;while(absolute.has(r+1))r++;
const stats=z=>{const y=[...z].sort((a,b)=>a-b);let mi=Infinity,ma=0;for(let i=1;i<y.length;i++){mi=Math.min(mi,y[i]-y[i-1]);ma=Math.max(ma,y[i]-y[i-1]);}return [y.length,y[0],y.at(-1),mi,ma]};
const report={same:blocks8.map(b=>[b.h,b.q2,b.q3]),terminal:r,coverage:[0,1,2].map(i=>Math.min(...sh.map(t=>t[i]))),tables:new Set(all8.map(a=>keyfull(a.mat))).size,allWin:new Set(all8.filter(a=>a.x===255).map(a=>keyfull(a.mat))).size, stats:heights.map(stats)};

const assert=(x,m)=>{if(!x)throw Error(m);};
assert(report.same.every(q=>q.join()==='89,2480,25785'),'cover counts');
assert(report.terminal===4729&&report.coverage.join()==='89,88,32','backward selection');
assert(report.tables===5990&&report.allWin===1,'distinct transfer tables');
const automata=[];
for(const pm of [130,9]){
 const Pm=nm(prep(P).row(pm)), K=new Map([[key(Pm),Pm]]), edges={},outputs={};
 for(const [k,z] of K){const S=new Set;for(const a of MS){const w=comp(z,a),s=key(w);S.add(s);if(!K.has(s))K.set(s,w);}
 edges[k]=[...S];outputs[k]=H(z)%3;}
 assert(K.size===7,'one initial state and six tail states');
 let prev=edges[key(Pm)];assert(prev.length===3,'three initial branches');
 const first=pm===130?1:2;
 for(const z of prev){assert(outputs[z]===first&&edges[z].length===1,'odd tail');const w=edges[z][0];
 assert(outputs[w]===3-first&&edges[w].join()===z,'two-cycle');}
 automata.push({pm,edges,outputs});
}
console.log(JSON.stringify({report,automata},null,2));