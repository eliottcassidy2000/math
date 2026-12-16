# Exact mask-9 retention at the minimum grouped-center budgets

For every genuine widening D=4^h with **h>=1**, the maximum number of mask-9 reads *among minimum-center designs* is

```
floor(3079 D / 91) + e_rail(h).
e_plus  = (2,2,3,2,2,2) repeated from h=1.
e_minus = (1,2,3,1,2,2) repeated from h=1.
```

Both six-exponent periods are minimal. This is a lexicographic optimum: first the minimum number of centers, then the largest possible mask-9 count. It applies only to the fixed-affine-center inventory model, where exactly 72D mandatory centers are excluded from the cost. It matches [Shannon's exact width-256 result](https://github.com/eliottcassidy2000/math/blob/f15340ccbab8396bbc673db3c0ee8b9b548572b9/research/collatz-widened-optimal-mask9-retention-sharp-256.md). The minimum-center cost itself has [the 30-exponent correction](https://github.com/eliottcassidy2000/math/blob/9a8c89279ccfd645ff309718a51ae05a6e6af5c9/research/weil-collatz-widened-cut-attained-all-powers-of-four.md), also [verified by Nemenyi](https://github.com/eliottcassidy2000/math/blob/7255cae986a3b8def990943c3161d9126257c698/research/collatz-widened-center-cut-attained-at-every-power-of-four.md).

## Second-price clock and the one cheap replacement

Let p be the old price, S its total price at mandatory centers, and B the sum of nonmandatory surpluses max(0,p−4). Let A9 be the mask-9 stock among mandatory and premium centers (premium means price above four). For the second price p/2+[mask=9], the surcharge constant is exactly H=(S+B)/2+A9. This follows directly from the type census: no price-four type offers mask 9, and a price-two type offering it offers exactly one. Thus the second price bound yields, at the old cut cost C,

```
x_9 <= 2C + H − 936D = A9 + (4C+S+B−1872D)/2.
```

The old rounding slack in parentheses is either 0 or 2. With no slack, buy only the mandatory, premium, and price-four layers. With two slack units, buy **one price-two center offering mask 9** and one fewer price-four center. This uses up the slack while retaining an additional mask-9 product. Select that price-two center by the same mask-96 then mask-530 priority used inside each price-four shape. The six-mask read trade saturates this new mask-9 stock. It can run in reverse: at D=4 on plus it is one reverse trade, giving 137 reads instead of the old 136. At D=256 the forward trade is 41 on plus and 42 on minus. The read segment is certified by its two distance-192 unit endpoints X±trade.

The **second price** retains 56 ceiling-residue terms after cancellation. Its pre-rounding correction has minimal width period 12,012, and the derived bound for x_9 increments by 406,428 per such step. Checking the 30 residues of 4^h at that width period gives the displayed two six-phase tables.

## Exact replay and lift

The first replay verifies the second-price clock. The second constructs both optima simultaneously on all 990 formal recurring width representatives in [9,513,504, 19,027,008) and at the small genuine widths. Add [the simultaneous period bank](https://github.com/eliottcassidy2000/math/blob/f15340ccbab8396bbc673db3c0ee8b9b548572b9/research/collatz-widened-optimal-mask9-retention-sharp-256.md#infinite-exact-transfer) on each progression: at width increment 9,513,504 it adds exactly 3,092,748,912 centers and 321,890,976 mask-9 reads, meeting both increments. The two rails use the same homogeneous block. All representatives use the actual full integer stock, not just the aggregate price. This does not settle arbitrary formal widths outside the covered progressions, product-owned raw calibration, or Collatz descent.

### Clock replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;

const slopes=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b,d]=Z[i],n=j*a*242/b;if(n>=31*242)continue;
 if(!slopes.has(n))slopes.set(n,[]);slopes.get(n).push(i);
}
const K=[...new Set([...slopes.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(k=>n%k===0)))];
const active=K.map(k=>[k,[...slopes.keys()].filter(n=>n%k===0)]);

const lcm=(a,b)=>a*b/gcd(a,b), L=Z.reduce((a,[b])=>lcm(a,b),1);
const ep=(neg,i,end)=>{const [a,b,d]=Z[i],s=neg?-1:1;return [(neg?12*(a-b)-d:d)-s*b+12*b*end,s*b].map(x=>x*(L/a))};
const mob=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s};
const divs=K.map(k=>K.filter(d=>k%d===0).map(d=>[d,mob(d)]).filter(z=>z[1]));
function packed(neg,secondary=false){
 const M=neg?1536*242*2000-373421865-12:373421865;
 const den=242*L,E=Z.flatMap((_,i)=>[0,1].map(e=>ep(neg,i,e))), C=new Map();
 let alpha=0n,beta=0n;
 function add(u,v,h,z){
  const U=BigInt(u+L*M)*BigInt(h),V=BigInt(v)*BigInt(h),R=BigInt(den);
 alpha+=BigInt(z)*U;beta+=BigInt(z)*V;
 const key=[((U%R)+R)%R,((V%R)+R)%R].join();
  C.set(key,(C.get(key)??0)+z);
 }
 for(let ki=0;ki<active.length;ki++){
  const [k,ns]=active[ki];const events=[];
  for(const n of ns)for(const i of slopes.get(n))for(let e=0;e<2;e++){const [u,v]=E[2*i+e];events.push([u,v,n,1<<i]);}
  events.sort((a,b)=>(a[0]+a[1])-(b[0]+b[1]));let arr=new Map();
  for(let j=0;j<events.length;){
   const [u,v]=events[j];do{const [,,n,b]=events[j++];const y=(arr.get(n)??0)^b;if(y)arr.set(n,y);else arr.delete(n);}while(j<events.length&&events[j][0]===u&&events[j][1]===v);
   if(j===events.length)break;
   const [w,z]=events[j],force=arr.get(4752)===584;
   const c=[...arr.values()].reduce((r,a)=>r+(secondary?cost(a)/2+Number(a===9):cost(a)),0),pay=force?c:Math.max(0,c-(secondary?2:4));
   if(pay)for(const [d,mu] of divs[ki]) {add(u,v,k/d,-pay*mu);add(w,z,k/d,pay*mu);}
  }
 }
 let P=1,pos=0,negMass=0;
 const terms=[];
 for(const [key,z]of C)if(z){const [a,b]=key.split(",").map(Number);if(!a&&!b) continue;P=lcm(P,den/gcd(a,den));pos+=Math.max(0,z);negMass+=Math.max(0,-z);terms.push([a,b,z]);}
 return {P,pos,negMass,terms,den,alpha:String(alpha),beta:String(beta)};
}


const P=12012,Q=242*L;
const E=(p,d)=>p.terms.reduce((r,[a,b,w])=>{const z=(a*d+b)%Q;return r+w*(z?Q-z:0);},0);
const rows=[[2,2,3,2,2,2],[1,2,3,1,2,2]];
for(const i of [0,1]){
 const a=packed(i),b=packed(i,true);
 if(b.alpha!=="3041032896"||b.beta!=="0"||b.terms.length!==56||b.P!==P)throw Error("second packed rate");
 const all=Array.from({length:P},(_,k)=>E(b,k+1));
 if(Math.min(...all)!==-103717152||Math.max(...all)!==145848384)throw Error("extrema");
 for(let t=1;t<P;t++)if(P%t===0&&all.every((x,k)=>x===all[(k+t)%P]))throw Error("short period");
 const cap=d=>{
   const c=Math.ceil(((1872*Q-Number(a.alpha))*d-E(a,d))/(4*Q));
   const h=(Number(b.alpha)*d+E(b,d))/Q;
   if(!Number.isInteger(h)) throw Error("noninteger price");
   return 2*c+h-936*d;
 };
 if(cap(1+P)-cap(1)!==406428||cap(256)!==8663-i)throw Error("transition");
 let d=4;
 for(let h=1;h<=30;h++){
   const actual=cap(d)-Math.floor(3079*d/91);
   if(actual!==rows[i][(h-1)%6])throw Error("dyadic table");
   d=d*4%P;
 }
 if(d!==4)throw Error("orbit closure");
 for(const q of [1,2,3])if(rows[i].every((x,j)=>x===rows[i][(j+q)%6]))throw Error("not minimal");
}

```

### Integer-stock replay (Node.js)

```js

const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,y)=>(x%y+y)%y, ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const divs=n=>{let v=[];for(let d=1;d*d<=n;d++)if(n%d===0){v.push(d);if(d*d!==n)v.push(n/d);}return v};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s;};
const P=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n))throw Error("phase");
 if(n===7502)throw Error("cap boundary");if(n>7502)continue;
 P.set(n,[...(P.get(n)??[]),i]);
}
const H=new Map(), W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
for(const [n,L] of P)for(const d of divs(n)) H.set(d,[...(H.get(d)??[]),[n,L]]);
const Q=Z.reduce((u,[a])=>lcm(u,242n*BigInt(a)),1n);
const cmp=([a,b],[c,d])=>a<c?-1:a>c?1:b<d?-1:b>d?1:0;

const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];

function prep(neg){
const s=neg?-1:1,M=neg?1536*242*2000-373421865-12:373421865,mod=M%242,Qn=Number(Q);
const E=Z.flatMap(([a,b,d],i)=>{const h=Qn/(242*a),x=h*(mod*a+(neg?12*(a-b)-d:d)-s*b),y=h*s*b;return [[x,y,1<<i],[x+12*b*h,y,1<<i]];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
const keys=new Map(),shapes=[],seq=[],aps=[],hm=new Map();
function term(e,h) {
 const k=e*8000+h;let j=hm.get(k);if(j!==undefined)return j;
 const [a,b]=E[e],a0=Math.floor(a*h/Qn),b0=Math.floor(b*h/Qn);
 j=aps.length;aps.push([a0,a*h-a0*Qn,b0,b*h-b0*Qn]);hm.set(k,j);return j;
}
let active=0;
for(let e=0;e+1<E.length;e++){
 active^=E[e][2];const [a,b]=E[e], [c,d]=E[e+1];if(a===c&&b===d||!active)continue;
 for(const [k,rows] of H){
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(active&(1<<j)),0);if(!a)continue;const i=A.indexOf(a);if(i<0)throw Error('new mask');v[i]++;seed||=n===4752&&a===584;}
  if(!v.some(Boolean))continue;
  const key=(seed?1:0)+':'+v.join();let i=keys.get(key);
  if(i===undefined){i=shapes.length;keys.set(key,i);shapes.push([v,seed]);}
  for(const h of divs(k)){const sign=mu(k/h);if(sign)seq.push([i,term(e,h),term(e+1,h),sign]);}
 }
}
const cost=v=>v.reduce((s,x,j)=>s+x*(W.get(A[j])??0),0);
const priced=v=>v.flatMap((x,j)=>W.has(A[j])&&x?[[A[j],x]]:[]).join(':');
const all=shapes.map(([v,seed],i)=>[v,seed,i,cost(v),priced(v)]);
for(const [v,seed,,p] of all)if(!seed){
  const a=v[A.indexOf(9)];
  if(Math.max(0,p/2+a-2)!==Math.max(0,p-4)/2+(p>4?a:0))
    throw Error("second-price difference not supported");
}
const med=all.filter(([v,s,i,p])=>!s&&p===4).sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)]||b[0][A.indexOf(530)]-a[0][A.indexOf(530)]);
return (D,secondary=false)=>{
 const V=aps.map(([a,r,b,t])=>a*D+b+Math.ceil((r*D+t)/Qn)),N=Array(shapes.length).fill(0);
 for(const [i,l,r,s]of seq)N[i]+=s*(V[r]-V[l]);
 const cap=A.map(()=>0), gp=A.indexOf(9), e584=A.indexOf(584);let S=0,B=0,bought=0,forced=0;
 for(const [v,is,i,p] of all)if(N[i]){
  if(N[i]<0)throw Error('negative stock');if(is){S+=N[i]*p;forced+=v[e584]*N[i];}
  else if(p>4){B+=(p-4)*N[i];bought+=N[i];}
  if(is||p>4)for(let j=0;j<A.length;j++)cap[j]+=v[j]*N[i];
 }
 const lower=Math.ceil((1872*D-S-B)/4);const slack=4*lower+S+B-1872*D;if(secondary&&slack===2){const extra=all.filter(([v,seed,i,p])=>!seed&&p===2&&v[gp]===1&&N[i]>0).sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)]||b[0][A.indexOf(530)]-a[0][A.indexOf(530)])[0];if(!extra)throw Error('no small center');extra[0].forEach((x,i)=>cap[i]+=x);++bought;}const t=34*D-cap[gp];if(t< -D||t>D||forced!==72*D)throw Error('target face '+D+' '+neg+' '+t+' '+forced);
 const out=X.map((x,j)=>x*D+t*([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
 const d=a=>out[A.indexOf(a)]-cap[A.indexOf(a)];
 const rem=new Map([...[48,72,3,5,386,208].map(a=>[a+',1',d(a)]),["36,1:260,1",d(260)],["36,2",Math.ceil((d(36)-d(260))/2)],["768,2",Math.ceil(d(768)/2)]]);
 for(const [v,,i,,key] of med){const n=rem.get(key);if(!(n>=0))throw Error('negative demand');const k=Math.min(n,N[i]);rem.set(key,n-k);bought+=k;if(k)for(let j=0;j<A.length;j++)cap[j]+=v[j]*k;}
 const def=A.flatMap((a,i)=>out[i]>cap[i]?[[a,out[i]-cap[i]]]:[]);
 return {D,neg,lower,bought,def,rem:[...rem.values()],t,slack};
}
}

const widthPeriod=Number(Q), f=[prep(0),prep(1)];
const dot=(a,b)=>{let x=a&b,t=0;for(;x;x&=x-1)t^=1;return t};
const trade=a=>[5,8,257].includes(a)?1:[1,9,260].includes(a)?-1:0;
for(const e of [-1,1]){
 const x=X.map((z,i)=>z+e*trade(A[i]));
 if(x.reduce((a,b)=>a+b)!==888||x[A.indexOf(584)]!==72||x.some(v=>v<0))
  throw Error("read face endpoint");
 for(let v=1;v<1024;v++)if(x.reduce((r,w,i)=>r+w*dot(A[i],v),0)<192)
  throw Error("read face distance");
}
function check(fn,d){
 const z=fn(d,true);
 if(![0,2].includes(z.slack)||z.bought!==z.lower||z.def.length||z.rem.some(Boolean))
  throw Error(JSON.stringify(z));
}
let h=0,r=1;const seen=new Map();let tested=0;
while(!seen.has(r)){
 seen.set(r,h);
 if(h>=3)for(const fn of f){check(fn,widthPeriod+r);tested++;}
 r=4*r%widthPeriod;h++;
}
if(h!==993||seen.get(r)!==3||tested!==1980)throw Error("residue orbit");
for(let d=4;d<2*widthPeriod;d*=4)for(const fn of f)check(fn,d);
console.log("Verified both optima on both rails at all recurring and small seeds.");

```
