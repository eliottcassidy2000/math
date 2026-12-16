# Exact grouped-center budgets at every power-of-four width

In the [grouped physical-product CRT model](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), the original weighted cut is attained on **both rails at every D=4^h, h>=0**. The finite result at h=0 is inherited. In particular the minimal 30-exponent correction after subtracting the ceiling of (650831/2002)·4^h, for h>=1, is now a correction to the true optimum, not merely to a lower bound. Compare the [30-exponent cut certificate](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) and the [full-width cut period](https://github.com/eliottcassidy2000/math/blob/43b9c94a7bc2a618fe456def7a0302dfac0249f3/research/weil-collatz-widened-center-cut-period-12012.md).

## Close the residue classes using a small interval

Let Q=9,513,504. The [integer period bank](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md) adds exactly (650831/2002)Q new centers and the requisite reads and distance on each step D↦D+Q. It works in the stabilized range because every full stock type has an affine increment independent of the initial residue. The primary cut increases by exactly the same amount, since 12,012 divides Q. Therefore a single sharply realized width in each residue class suffices, not an integer search at every physical width.

The orbit of 4^h mod Q has three initial residues and 990 recurring residues. For each recurring representative r with 0<=r<Q, use the *formal* width Q+r, which lies in [Q,2Q), whether or not it is itself a power of four. The replay verifies the actual integral purchase at all 1,980 rail/representative pairs. Every power of four at least 2Q lies on one of the resulting arithmetic progressions and is above that seed. The replay checks the smaller powers separately and the known D=1 result supplies the trivial initial case. The claim is about all genuine powers of four and the certified formal progressions, not all integer widths.

## Replay structure and provenance

This uses [the mask-96 priority](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) for each of the nine priced shapes. The six-mask trade adds one each of 5,8,257 and removes one each of 1,9,260. Its multiplier is 34D minus the bought mask-9 stock, so it needs no search. In particular 42 trades at D=256 already get the exact center cost on both rails; retaining the largest possible number of mask-9 reads among minimum-cost banks is a separate objective. Two unit-scale read profiles verify all 1,023 cuts; convexity then certifies the integral profile for any multiplier in [0,D]. All type purchases are integral, select distinct physical products within their centers, and leave all 30 read quotas satisfied.

For speed the replay compiles the half-open Möbius census to differences of endpoint ceilings. It splits each numerator coefficient into quotient and remainder modulo Q *before* multiplication, so exact integers within binary64 range suffice on [1,2Q]. In the quotient fed to Math.ceil, a noninteger is at least 1/Q from an integer and the rounding error is much smaller. The actual same-center factorizations follow the inherited affine lift; this does not prove Collatz convergence or price square radius.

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
const med=all.filter(([v,s,i,p])=>!s&&p===4).sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)]||b[0][A.indexOf(530)]-a[0][A.indexOf(530)]);
return D=>{
 const V=aps.map(([a,r,b,t])=>a*D+b+Math.ceil((r*D+t)/Qn)),N=Array(shapes.length).fill(0);
 for(const [i,l,r,s]of seq)N[i]+=s*(V[r]-V[l]);
 const cap=A.map(()=>0), gp=A.indexOf(9), e584=A.indexOf(584);let S=0,B=0,bought=0,forced=0;
 for(const [v,is,i,p] of all)if(N[i]){
  if(N[i]<0)throw Error('negative stock');if(is){S+=N[i]*p;forced+=v[e584]*N[i];}
  else if(p>4){B+=(p-4)*N[i];bought+=N[i];}
  if(is||p>4)for(let j=0;j<A.length;j++)cap[j]+=v[j]*N[i];
 }
 const t=34*D-cap[gp];if(t<0||t>D||forced!==72*D)throw Error('target face');
 const out=X.map((x,j)=>x*D+t*([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
 const d=a=>out[A.indexOf(a)]-cap[A.indexOf(a)];
 const rem=new Map([...[48,72,3,5,386,208].map(a=>[a+',1',d(a)]),["36,1:260,1",d(260)],["36,2",Math.ceil((d(36)-d(260))/2)],["768,2",Math.ceil(d(768)/2)]]);
 for(const [v,,i,,key] of med){const n=rem.get(key);if(!(n>=0))throw Error('negative demand');const k=Math.min(n,N[i]);rem.set(key,n-k);bought+=k;if(k)for(let j=0;j<A.length;j++)cap[j]+=v[j]*k;}
 const lower=Math.ceil((1872*D-S-B)/4),def=A.flatMap((a,i)=>out[i]>cap[i]?[[a,out[i]-cap[i]]]:[]);
 return {D,neg,lower,bought,def,rem:[...rem.values()],t};
}
}

const periods=Number(Q),f=[prep(0),prep(1)];
const dot=(a,b)=>{let x=a&b,t=0;for(;x;x&=x-1)t^=1;return t;};
const move=a=>[5,8,257].includes(a)?1:[1,9,260].includes(a)?-1:0;
for(const u of [0,1]){
 const x=X.map((z,i)=>z+u*move(A[i]));
 if(x.reduce((r,w)=>r+w)!==888||x.some(z=>z<0)||x[A.indexOf(584)]!==72)
   throw Error("endpoint of read segment");
 for(let v=1;v<1024;v++)if(x.reduce((r,w,i)=>r+w*dot(A[i],v),0)<192)
   throw Error("segment distance");
}
function check(fn,D){
 const z=fn(D);
 if(z.lower!==z.bought||z.def.length||z.rem.some(Boolean))
   throw Error(JSON.stringify(z));
}
let checked=0,r=1,h=0;const seen=new Map();
while(!seen.has(r)){
 seen.set(r,h);
 if(h>=3)for(const fn of f){check(fn,periods+r);checked++;}
 r=4*r%periods;h++;
}
if(periods!==9513504||h!==993||seen.get(r)!==3||checked!==1980)
 throw Error("residue coverage");
for(let D=4;D<2*periods;D*=4)for(const fn of f)check(fn,D);
console.log("All 990 recurring residue classes, both rails, and all small nontrivial widths verified.");

```
