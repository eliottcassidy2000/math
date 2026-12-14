
const S=10n**18n;
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b);
const R=(a,b=1)=>[floor(BigInt(a)*S,BigInt(b)),ceil(BigInt(a)*S,BigInt(b))];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){const v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(v[0],S),ceil(v[3],S)];}
function div(a,b){if(b[0]<=0n)throw Error('divisor');const v=[a[0],a[1]].flatMap(x=>[b[0],b[1]].map(y=>[floor(x*S,y),ceil(x*S,y)]));return [v.reduce((s,t)=>s<t[0]?s:t[0],v[0][0]),v.reduce((s,t)=>s>t[1]?s:t[1],v[0][1])];}
function rt(x){if(x<0n)throw Error('sqrt');let a=0n,b=1n;while(b*b<=x)b*=2n;while(b-a>1n){const z=(a+b)/2n;if(z*z<=x)a=z;else b=z;}return a;}
const sqrt=a=>[rt(a[0]*S),rt(a[1]*S)+1n];
const k=(a,n)=>mul(a,R(n)),sign=x=>x[0]>0n?1:x[1]<0n?-1:0;
function cay(u,e){
 const t=sqrt(e),x=add(t,div(mul(R(3,2),sub(u,R(2))),t)),A=sqrt(mul(R(1,2),add(u,x))),B=sqrt(mul(R(1,2),sub(u,x)));
 return [add(sub(R(2),k(A,2)),t),k(B,4),add(R(-12),k(t,2)),k(B,4),add(add(R(2),k(A,2)),t)];
}
function ev(a,y){return [...a].reverse().reduce((s,x)=>add(mul(s,y),x),R(0));}
function det(M){if(!M.length)return R(1);let z=R(0);for(let i=0;i<M.length;i++){const q=mul(M[0][i],det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))));z=i%2?sub(z,q):add(z,q);}return z;}
function disc(F){const G=F.slice(1).map((s,j)=>k(s,j+1)),V=Array.from({length:7},()=>Array.from({length:7},()=>R(0)));
 for(let j=0;j<3;j++)for(let i=0;i<5;i++)V[j][j+i]=F[4-i];
 for(let j=0;j<4;j++)for(let i=0;i<4;i++)V[j+3][j+i]=G[3-i];
 return div(det(V),F[4]);}
function check(a,pts,s){const v=pts.map(([x,y])=>sign(ev(a,R(x,y)))).join();if(v!==s)throw Error('signs '+v);return v;}
const q1=cay(R(1293,380),R(41,20)),q2=cay(R(1293,380),R(117,19)),D=disc(q1);if(sign(D)!==-1)throw Error('disc');
const good=check(q2,[[-1,1],[-3,4],[-1,4],[1,2],[3,5],[7,10]],'1,-1,1,1,-1,1');
const h1=cay(R(3),mul(R(1,2),sub(R(7),sqrt(R(13))))),h2=cay(R(3),mul(R(1,2),add(R(7),sqrt(R(13)))));
const s1=check(h1,[[-3,2],[-1,1],[1,5],[1,4],[4,5],[1,1]],'1,-1,1,-1,-1,1');
const s2=check(h2,[[-11,10],[-3,4],[-1,4],[2,5],[1,2],[4,5]],'1,-1,1,1,-1,1');
console.log(JSON.stringify({disc:D.map(x=>Number(x)/Number(S)),good,s1,s2}));

const term=(i=0,j=0,c=1n)=>new Map([[i+':'+j,c]]);
function ap(...args){let z=new Map();for(const p of args)for(const [k,v] of p){const s=(z.get(k)||0n)+v;if(s)z.set(k,s);else z.delete(k);}return z;}
const np=p=>new Map([...p].map(([k,v])=>[k,-v])),sp=(a,b)=>ap(a,np(b));
function mp(a,b){const z=new Map();for(const [k,v] of a)for(const [l,w] of b){const [i,j]=k.split(':').map(Number),[x,y]=l.split(':').map(Number),q=(i+x)+':'+(j+y),t=(z.get(q)||0n)+v*w;if(t)z.set(q,t);else z.delete(q);}return z;}
const cp=(a,c)=>mp(a,term(0,0,BigInt(c))), pp=(a,n)=>n?mp(a,pp(a,n-1)):term(), one=term();
const u=term(1),v=term(0,1),d=sp(u,cp(one,2)),ss=sp(cp(u,3),cp(one,2)),L4=sp(cp(one,6),u),B4=sp(mp(d,ss),cp(v,8)),um=sp(u,one);
const r1=sp(mp(u,L4),cp(one,10));
const r0=ap(mp(u,B4),cp(pp(u,3),-2),cp(pp(u,2),10),cp(u,-10),cp(mp(ap(u,one),v),10));
const i1=ap(mp(L4,pp(u,2)),cp(mp(u,um),-20),cp(pp(um,2),25));
const i0=ap(mp(B4,pp(u,2)),cp(mp(mp(u,um),v),20));
const b5=ap(mp(sp(pp(r1,2),mp(L4,i1)),ss),cp(mp(r1,r0),2),mp(sp(cp(pp(u,2),4),B4),i1),np(mp(L4,i0)));
if(sp(b5,mp(cp(u,4),ap(cp(d,-15),cp(v,-10)))).size)throw Error('B5 remainder');
const G=cp(d,9),zero=new Map(),z0=[zero,one],C=a=>[a,zero],A=(...vs)=>[ap(...vs.map(x=>x[0])),ap(...vs.map(x=>x[1]))],K=(x,c)=>x.map(y=>cp(y,c)),N=x=>K(x,-1);
function M(x,y){const r=mp(x[1],y[1]);return [sp(mp(x[0],y[0]),mp(G,r)),ap(mp(x[0],y[1]),mp(x[1],y[0]),mp(ss,r))];}
const J4=A(K(z0,4),C(cp(d,12)),M(C(d),A(C(ss),N(z0)))),A2=A(K(z0,2),C(cp(d,3))),u2=pp(u,2);
const U=A(J4,C(ap(cp(u2,-3),cp(u,6),cp(one,-3))),K(z0,9));
const V=A(K(J4,-3),C(ap(cp(u2,6),cp(u,-12),cp(one,6))),K(z0,-2));
const W=A(J4,K(A2,-6),K(z0,9),C(ap(np(u2),cp(u,6),cp(one,-9))));
const H=A(M(A2,U),K(M(z0,V),2));
const b6=A(M(M(H,H),A(C(ss),N(z0))),M(C(G),M(A(C(cp(u2,4)),N(J4)),M(W,W))));
if(sp(b6[1],mp(cp(d,216),mp(d,sp(one,d)))).size)throw Error('B6 remainder');
console.log('symbolic fifth and sixth differences certified');
