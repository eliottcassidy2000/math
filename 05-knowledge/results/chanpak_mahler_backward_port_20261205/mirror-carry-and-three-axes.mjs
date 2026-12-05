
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

const C=B=>B.map((_,i)=>B.reduce((z,v,j)=>z|((v>>i&1)<<j),0));
function mulB(A,B){let C=Array(9).fill(0n);for(let i=0;i<9;i++)if(A[i])for(let j=0;j<9;j++)if(B[j])C[3*(j>=3?j/3|0:i/3|0)+(i%3||j%3)]+=A[i]*B[j];return C;}
function read(a){
 const Q=base[5], bs=[P,Q,C(Q),C(P)];let state=[[1n,...Array(8).fill(0n)],[1n,...Array(8).fill(0n)]];
 for(let i=0;i<4;i++){const m=prep(bs[i]).row(a[i]);state=state.map((u,j)=>mulB(u,[...m[j]].map(BigInt)));}
 return String(state.reduce((a,m,k)=>a+BigInt(k+1)*(m[0]+m[1]+m[3]+m[4]),0n));
}
let t=[];for(const δ of [0,1])for(const p of [130,9])for(let j=0;j<2;j++)t.push(read([p,[18,68][j]^δ,[59,109][j]^δ,125]));
console.log(t);
const V=(a)=>a.reduce(([t,o,c],n)=>[t+n*(n+1n)*(n+2n)/6n,o+n*(2n*n*n+1n)/3n,c+n*n*n],[0n,0n,0n]);
const diff=(a,b)=>V(b).map((x,i)=>String(x-V(a)[i])).join();
const axes=[
 (k)=>{let u=2n+k;return [[u*u-u,u*u-1n,u*u+u],[u*u-u-1n,u*u+1n,u*u+u-1n]];},
 (k)=>{let X=440n,Y=254n;for(let i=0n;i<12n*k;i++)[X,Y]=[2n*X+3n*Y,X+2n*Y];let S=(X-23n)/3n,D=Y/2n,a=(7n*S+83n)/8n,b=(S+D)/2n,c=(S-D)/2n;return [[a,b,c],[a-8n,b+7n,c+7n]];},
 (k)=>{let X=147n,D=60n;for(let i=0n;i<4n*k;i++)[X,D]=[5n*X+12n*D,2n*X+5n*D];let S=(X+9n)/2n,a=(S+D)/2n,b=(S-D)/2n,c=(5n*S-42n)/6n;return [[a,b,c],[a-5n,b-5n,c+6n]];},
 (k)=>{let X=12n,D=7n;for(let i=0n;i<2n*k;i++)[X,D]=[2n*X+3n*D,X+2n*D];let S=X-3n,a=(S+D)/2n,b=(S-D)/2n,c=(2n*S+9n)/3n;return [[a,b,c],[a+2n,b+2n,c-3n]];}
];
for(let k=0n;k<20n;k++)for(let j=0;j<4;j++){const [a,b]=axes[j](k);if([...a,...b].some(x=>x<=0n)||diff(a,b)!==['1,0,0','0,2,0','0,0,2','0,1,1'][j])throw Error('Pollock axis '+j+' at '+k);}
console.log(V(axes.slice(0,3).flatMap(f=>f(0n)[0])).map(String));
const conv=B=>B.map((_,i)=>B.reduce((z,v,j)=>z|((v>>i&1)<<j),0));
let data={};
for(const [family,bs,v,u] of [['7',base,1719,248],['8',bank8,5157,496]]) {
 const ds=new Map();let max=0;
 for(let i=0;i<bs.length;i++){const b=bs[i],p=prep(b).D,q=prep(conv(b)).D;
 function rec(j,x,y,a){if(j===b.length){max=Math.max(max,Math.abs(y));if(!ds.has(y))ds.set(y,new Map());const m=ds.get(y);if(!m.has(x))m.set(x,{i,a});return;} for(let e=-1;e<=1;e++)rec(j+1,x+e*p[j],y+e*q[j],[...a,e]);}rec(0,0,0,[]);
 }
 const C=Math.floor(max/(v-u));const E=new Map();for(let s=-C;s<=C;s++){let a=new Map;for(let t=-C;t<=C;t++)if(ds.has(v*s-u*t))a.set(t,ds.get(v*s-u*t));E.set(s,a);}
 const reach=(rev)=>{const s=new Set([0]);for(const i of s){if(!rev)for(const j of E.get(i).keys())s.add(j);else for(const [j,a] of E)if(a.has(i))s.add(j);}return s;};
 const R=[...reach(false)].filter(i=>reach(true).has(i));
 const output=R.map(i=>[i,[...E.get(i)].filter(([j])=>R.includes(j)).map(([j,m])=>[j,m.size,[...m.keys()].slice(0,12)])]);
 
const M=R.map(i=>R.map(j=>E.get(i).get(j)?.size??0));
const dup=[];
for(const i of R){const S=new Map();for(const [j,m] of E.get(i))if(R.includes(j))for(const a of m.keys()){const r=(a%v+v)%v;if(S.has(r))dup.push([i,S.get(r),[j,a]]);S.set(r,[j,a]);}}
let cnt=Array(R.length).fill(0n);cnt[0]=1n;const ct=[];for(let k=1;k<=8;k++){cnt=M[0].map((_,j)=>cnt.reduce((s,x,i)=>s+x*BigInt(M[i][j]),0n));ct.push(String(cnt[0]));}
let o=M.map(()=>1);for(let t=0;t<100;t++){let a=M.map(r=>r.reduce((s,x,i)=>s+x*o[i],0));let c=a[0];o=a.map(x=>x/c);if(t===99)data[family]={M,dup,ct,growth:c,R};}

} console.log(data);
