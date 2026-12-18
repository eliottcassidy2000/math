# Fast residual quotient for the order-75 Witt shear

This supplies a smaller replay for [Hadamard's capped fence](https://github.com/eliottcassidy2000/math/blob/ca414d3466d6f3fbea6971390df899b5fef42af7/research/witt-order75-cap75-fence-and-triangle-symmetry.md) and [Shannon's full cap-76 result](https://github.com/eliottcassidy2000/abstract-structures/blob/4ea07220cd0c42b12c915def0088c8a57cdab501/abstract-concepts/witt-order75-sharp-global-equal-slot-cap76.md). It is an independent implementation of the same local residual calculation, not a fresh theorem about the global certificate.

In the adapted shear slot write u,a,d for its first three Witt coordinates. The source with p=5,e=2 has raw initial weights 2,5,0 and the corrected letter R=u^25 d−4a^10 of order 75. The killed-filter quotient at order 75 can be computed with two rules:

1. Discard any monomial with 2 deg_u+5 deg_a≥75 *while multiplying and exponentiating*, not just after expansion. Ordinary weight is additive and nonnegative in this adapted carrier, so discarding cannot lose a term that contributes to a smaller order. Subtraction can only raise actual order.
2. Replace a^10 by 4u^25 d at any surviving monomial. The replacement has the same initial raw degree, and the discarded error is a multiple of R. Among the resulting monomials, deg_a<10 and the exact no-cancellation basis guarantees that no further low-order relation occurs.

For general odd p and 2≤e<p the same principle works through any raw cut H≤(2e−1)p², using monomial weights e,(e−1)p,(e−2)p² and the relation a^(2p)=u^(p²)d/c_e. Above that cut one must keep positive R-powers. This quotient does not drop the initial Witt carry in the shear: the two translation coordinates are still constructed by the integral ghost polynomials. It just avoids computing coefficients in a known dead ideal.

Exact replay agreed on all weights 113–150 at cap 75. This includes all 31 new weights 120–150, with 110,611 opposed-sector columns and zero joint nullity. Shannon independently closed the range before this report; the additional result here is the quotient rule and shorter executable replay.

```js
const LOW=Number(process.argv[2]||120),HI=Number(process.argv[3]||150);
const report=x=>console.log(x.join(','));
function run(D=100,H=75,cap=D,p=5,e=2,carry=true){
const w=[1,1,p,p,p*p,p*p,2*p*p],k=w.map(v=>Math.floor(D/v)+1),s=[1];for(let i=1;i<7;i++)s.push(s[i-1]*k[i-1]);const de=n=>s.map((a,i)=>Math.floor(n/a)%k[i]),en=v=>v.reduce((a,b,i)=>a+b*s[i],0);
const mod=a=>(a%p+p)%p;
const add=(m,k,v)=>{let z=(m.get(k)||0)+v;if(z)m.set(k,z);else m.delete(k)};
const ad=(m,k,v)=>{let z=mod((m.get(k)||0)+v);if(z)m.set(k,z);else m.delete(k)};
const mul=(a,b,f=ad)=>{const c=new Map;for(const[i,v]of a)for(const[j,u]of b)f(c,i+j,v*u);return c};
const pow=(a,n,f=ad)=>{let r=new Map([[0,1]]);while(n--)r=mul(r,a,f);return r};
const raw=(i)=>new Map([[s[i],1]]);
const sum=(a,b,j=1,f=ad)=>{const c=new Map(a);for(const [i,v]of b)f(c,i,j*v);return c};
const S0=sum(raw(0),raw(1));let S1=sum(raw(2),raw(3)),S2=sum(raw(4),raw(5));
if(carry){
for(let i=1,b=1;i<p;i++){b=b*(p+1-i)/i;add(S1,i*s[0]+(p-i)*s[1],-b/p);}
let n=sum(sum(pow(raw(0),p*p,add),pow(raw(1),p*p,add),1,add),pow(S0,p*p,add),-1,add);
let r=sum(sum(pow(raw(2),p,add),pow(raw(3),p,add),1,add),pow(S1,p,add),-1,add);
n=sum(n,r,p,add);
for(const[i,v]of n){if(v%(p*p))throw Error("bad numerator");ad(S2,i,v/(p*p));}
}
S1=new Map([...S1].map(([i,v])=>[i,mod(v)]).filter(x=>x[1]));
const inv=a=>[0,1,3,2,4][a];
const c=mod((e-1)*inv(2*e));
const X=[S0,S1,S2,sum(mul(pow(S0,p*p),S2),pow(S1,2*p),-c)];
const Y=[raw(1),raw(3),raw(5),sum(mul(pow(raw(1),p*p),raw(5)),pow(raw(3),2*p),-c)];
const low=i=>2*(i%k[0])+5*(Math.floor(i/s[2])%k[2])<75;
const trmul=(A,B)=>{let C=new Map;for(const[i,v]of A)for(const[j,u]of B){let h=i+j;if(low(h))ad(C,h,v*u);}return C};const sw=[1,p,p*p,2*p*p],rw=[e,(e-1)*p,(e-2)*p*p,(2*e-1)*p*p];
const bp=Q=>Q.map((r,i)=>{const a=[new Map([[0,1]])];for(let j=1;j<=Math.floor(D/sw[i]);j++)a.push(trmul(a.at(-1),r));return a});
const xp=bp(X),yp=bp(Y);
const tab=Array.from({length:D+1},()=>[]);
for(let i=0;i*sw[3]<=cap;i++)for(let j=0;j*sw[2]+i*sw[3]<=cap;j++)for(let b=0;b<2*p&&b*p+j*sw[2]+i*sw[3]<=cap;b++)for(let a=0;a+b*p+j*sw[2]+i*sw[3]<=cap;a++){
 const d=a+b*p+j*sw[2]+i*sw[3];if(a*rw[0]+b*rw[1]+j*rw[2]+i*rw[3]>=H)tab[d].push([a,b,j,i]);}
const expand=(P,x)=>x.reduce((r,a,i)=>trmul(r,P[i][a]),new Map([[0,1]]));
const xc=tab.map(t=>t.map(x=>expand(xp,x))),yc=tab.map(t=>t.map(x=>expand(yp,x)));
function restrict(P){let r=new Map;for(const[i,v]of P){if(!low(i))continue;const u=Math.floor(i/s[2])%k[2],n=Math.floor(u/10);ad(r,i+n*(25*s[0]+s[4]-10*s[2]),v*4**n);}return r;}
let out=[],witness=null;
for(let d=LOW;d<=D;d++){const bank=new Map, cols=[];let n=0;
 for(let l=0;l<=d;l++)for(let i=0;i<xc[l].length;i++)for(let j=0;j<yc[d-l].length;j++){
 let f=restrict(trmul(xc[l][i],yc[d-l][j]));n++;
 while(f.size){let key=-1;for(const a of f.keys())if(a>key)key=a;const val=f.get(key);
 if(!bank.has(key)){bank.set(key,f);break;}
 const g=bank.get(key),q=mod(-val*inv(g.get(key)));for(const[i,j]of g)ad(f,i,q*j);}
 
 }
 if(n){out.push([d,n,n-bank.size]); report(out.at(-1));}
}return {out,witness};}

const expected=[3759,3884,4009,4160,4265,4398,4444,4490,4558,4580,4626,4584,4542,4518,4448,4398,4259,4120,3995,3824,3669,3424,3179,2944,2663,2394,2034,1674,1320,920,529];
const out=run(HI,75,75).out;
if(LOW>=120 && (out.length!==HI-LOW+1||out.some(([d,n,k])=>k!==0||expected[d-120]!==n)))throw Error("Cap-75 regression");

```
