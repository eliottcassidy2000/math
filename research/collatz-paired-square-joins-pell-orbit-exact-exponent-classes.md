# Exact exponent classes for the horizon-32 paired square joins

In the [horizon-32 witness](../research/collatz-shared-raw-square-joins-exact-horizon-32-pell-witness.md), fix k=7 and start the Pell orbit at (2,1). Exactly 16 exponent classes modulo 15,472,074,946,510,848 produce the joint marked seed. The least nonnegative accepted exponent in this orbit is 1,396,758,314,638,357; no minimum over other Pell orbits or tape pairs is claimed.

The odd-prime norm gives four coordinate-sign choices. Dividing by the norm-30 starting element turns those into discrete logarithms. The dyadic recurrence has period 2,097,152, with eight accepted phases. CRT on these exponent clocks gives the 16 classes.

```js
const mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n&1n)r=r*x%p;return r;}
function fact(n){let f=[];for(let q=2n;q*q<=n;q++)while(n%q===0n){f.push(q);n/=q;}if(n>1n)f.push(n);return f;}
const answer=(()=>{const p=14755320499n,C=12460108455n,R=2944409909n,r=3486784401n;
if(fact(p).join()!==String(p))throw Error('not prime');
const E=[5n,2n],one=[1n,0n],mul=(a,b)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)],power=(a,n)=>{let b=one;for(;n;n>>=1n,a=mul(a,a))if(n%2n)b=mul(b,a);return b;},key=a=>a.join(":");
let order=p-pw(6n,(p-1n)/2n,p);if(order===1n)throw Error("legendre normalization");if(order!==p-1n)order=p+1n;
for(let q of new Set(fact(order)))while(order%q===0n&&key(power(E,order/q))===key(one))order/=q;
const t=BigInt(Math.ceil(Math.sqrt(Number(order)))),baby=new Map;let u=one;for(let i=0n;i<t;i++,u=mul(u,E))baby.set(key(u),i);
const stride=power(E,mod(-t,order));
const rt=(a)=>{let z=pw(mod(a,p),(p+1n)/4n,p);return mod(z*z-a,p)===0n?[z,mod(-z,p)]:[]};
const targets=[];for(let x of rt(C*pw(2n,p-2n,p)))for(let y of rt((3n*x*x-10n)*pw(2n,p-2n,p))){
 let v=mul([3n*x,y],[6n,p-1n]).map(u=>u*pw(30n,p-2n,p)%p);
 for(let j=0n;j<=t;j++,v=mul(v,stride)){let i=baby.get(key(v));if(i!==undefined){targets.push(mod(j*t+i,order));break;}}
}
function dinv(a,m){let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return mod(c,m)}
const res=[];for(let k=7;k<=9;k++){
 const M=2**(3*k+2), m=BigInt(M), t0=mod((2n**BigInt(3*k)-R)*dinv(r,2n*m),2n*m), want=Number(mod((p*t0+C)/2n,m));if((p*t0+C)%2n)throw Error("integrality");
 let x=2,y=1,e=0, hit=[];do{if(x*x%M===want)hit.push(e);[x,y]=[(5*x+4*y)%M,(6*x+5*y)%M];e++;}while(x!==2||y!==1);
 const d=gcd(order,BigInt(e)),arr=[];for(let a of targets)for(let b of hit){if((BigInt(b)-a)%d)continue;let q=BigInt(e)/d,n=mod((BigInt(b)-a)/d*dinv(order/d,q),q);arr.push(String(a+order*n));}
 res.push({k,want,period:e,hit,candidates:arr});if(arr.length)break;
}
return [String(order),targets.map(String),res];})();
const [o,,[d]]=answer,T=BigInt(o)*BigInt(d.period)/gcd(BigInt(o),BigInt(d.period));
if(o!=="14755320498"||T!==15472074946510848n||d.k!==7||new Set(d.candidates).size!==16||d.candidates.map(BigInt).reduce((a,b)=>a<b?a:b)!==1396758314638357n)throw Error("orbit classes");
console.log(answer);
```
