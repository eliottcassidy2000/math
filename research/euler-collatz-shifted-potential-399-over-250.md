# Exact envelope exponent at height intercept 399/250

Optimize the two shifts in [Hadamard's 8/5 proof](./hadamard-collatz-exact-envelope-intercept-eight-fifths.md). For the same exact Haar survivor exponent, the height condition can be weakened further to **n>λK+399/250** (b=1.596). Take d=300431/500000 and a=7259/50000 in V(W)=(W−d)^q−a, with q and ρ unchanged.

In the high zone put x=1/(W−d), at most 1/(2−d). The concave numerator is
```
F(x) = ((1/2−(d/2)x)^q + (3/2+(d/2+1/(2b))x)^q − (1/2)^q − (3/2)^q)/2.
```
The same tangent interval argument controls x^(−q)F(x); in the low zone the monotonicity test is evaluated at W=1. The exact outward-rounded ledger below gives:
```
upper high-zone charge (times 10^32)  494799966988666948435748690961
available high-zone budget            494968660156951128694800509301
lower low-zone slack                     2608095506131302960299954618
```
Both inequalities are strict. This is a small threshold improvement, not a claim of optimality for the translated potential or of a pointwise descent theorem.

```js

const P=10n**32n;
const exact=(n)=>[BigInt(n)*P,BigInt(n)*P];
const fl=(a,b)=>{if(b<=0n)throw Error('positive denominator');return a>=0n?a/b:-((-a+b-1n)/b)};
const lo=(a)=>a.reduce((u,v)=>u<v?u:v), hi=(a)=>a.reduce((u,v)=>u>v?u:v);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){const c=a.flatMap(x=>b.map(y=>x*y));return [fl(lo(c),P),-fl(-hi(c),P)]}
function div(a,b){if(b[0]<=0n)throw Error('division interval');const c=a.flatMap(x=>b.map(y=>fl(P*x,y)));return [lo(c),hi(c)+1n]}
const r=(a,b)=>div(exact(a),exact(b)),one=exact(1),zero=exact(0);
function smallLog(z){const x=div(sub(z,one),add(z,one));if(x[0]<0n||x[1]>P*34n/100n)throw Error('log range');const xx=mul(x,x);let t=x,s=zero;for(let j=0;j<40;j++){s=add(s,div(t,exact(2*j+1)));t=mul(t,xx);}s=mul(exact(2),s);return [s[0],s[1]+1n];}
const LN2=smallLog(exact(2));
function logPt(x){if(x<=0n)throw Error('log positive');let z=[x,x],k=0;
 if(x<P){while(z[0]<P){z=mul(z,exact(2));--k}}
 else while(z[1]>2n*P){z=div(z,exact(2));++k}
 return add(smallLog(z),mul(exact(k),LN2));
}
function log([a,b]){return[logPt(a)[0],logPt(b)[1]]}
function expPt(z){if(z<0n)return div(one,expPt(-z));if(z>8n*P)throw Error('exp range');let t=one,s=t;
 for(let i=1;i<=90;i++){t=div(mul(t,[z,z]),exact(i));s=add(s,t);}return [s[0],s[1]+1n];}
function exp([a,b]){return [expPt(a)[0],expPt(b)[1]]}
const pow=(a,b)=>exp(mul(b,log(a))),q=div(log(div(LN2,log(r(3,2)))),log(exact(3)));
const u=r(1,2),v=r(3,2),d=r(300431,500000),c=r(125,399),a=r(14518,100000),p=div(d,exact(2)),s=add(c,p);
const pu=pow(u,q),pv=pow(v,q),rho=div(add(pu,pv),exact(2));
const x1=x=>sub(u,mul(p,x)),x2=x=>add(v,mul(s,x));
const F=x=>div(sub(add(pow(x1(x),q),pow(x2(x),q)),add(pu,pv)),exact(2));
const G=x=>mul(div(q,exact(2)),sub(mul(s,pow(x2(x),sub(q,one))),mul(p,pow(x1(x),sub(q,one)))));
let maxUpper=0n;
const end=div(one,sub(exact(2),d)),N=512;
for(let i=0;i<N;i++){
 const l=mul(end,r(i,N)),h=mul(end,r(i+1,N)),m=i?mul(end,r(2*i+1,2*N)):zero;
 for(const b of [l,h])if(b[0]>0n){const upper=div(add(F(m),mul(G(m),sub(b,m))),pow(b,q))[1];if(upper>maxUpper)maxUpper=upper;}
}
const budget=mul(a,sub(one,rho));
const low=sub(sub(mul(rho,pow(sub(one,d),q)),div(pow(sub(add(v,c),d),q),exact(2))),mul(sub(rho,u),a));
if(maxUpper>=budget[0]||low[0]<=0n||sub(pow(sub(one,d),q),a)[0]<=0n)throw Error('drift failed');
console.log([maxUpper,budget[0],low[0]].map(String));


```
