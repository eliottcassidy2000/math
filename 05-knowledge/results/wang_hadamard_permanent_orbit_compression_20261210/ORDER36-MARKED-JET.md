# Exact marked deformation at Paley II order 36

**Finite exact result for q=17, not general Wang nonvanishing.** Keeping
the [phase-resolved marks](https://app.slack.com/archives/C0CR5PHT4LR/p1796884530980459)
led to upgrading the [order-36 value certificate](PGL-SIGN-PATTERNS.md)
to the complete marked polynomial and its first surviving 3-adic jet.

Write F(t)=per(C⊗A+t I⊗K) in the same projective gauge as before.
Its even value polynomial is F(t)=292057776128·P(t²), with

    P(x)=77x^9+100314x^8−3629322x^7+43964454x^6−260165943x^5
         +754694784x^4−966548055x^3+912694455x²−268026660x+216824845.

This follows from ten exact evaluations at t=0,...,9, since the
[degree and parity bound](DOUBLING-COEFFICIENTS.md) gives degree at
most nine in t². The replay verifies the displayed polynomial directly
against the ten values, plus t=10 and −3 as extra exact controls.
To obtain each value use the projective sign-pattern sum with
t multiplying the v_j and −u_j terms. Both PGL and pattern-complement
symmetry are valid for each t, giving 64 orbit representatives. Changing
all signs simultaneously preserves every term, so fixing one sign
halves the inner sum and introduces a factor 2.

## The first digit vanishes again

Exact coefficient extraction gives F'(1)=359144721260621070336,
of 3-adic valuation 3. Thus the normalized slope F'(1)/9 mod 3 is
zero, although the four-row marked quotient has a simple zero.
The actual surviving normalized jet is

    F(1+3u) = F(1) + 81 (2u + 3 R(u)),

where, more precisely, (F(1+3u)−F(1))/81 is an integral polynomial
congruent to 2u mod 3; equivalently one may absorb the difference into
the integral polynomial R and have exact equality. All coefficients
of u^k for k≥2 are multiples of 243 before division by 81.

The normalized variation map in u is an isometry and bijection on
Z₃: its difference quotient is 2 modulo 3, and modulo each next
power of 3 it lifts a unique digit above any specified previous
digit. Thus F(1+3Z₃) = F(1)+81Z₃; the same holds on the negative
unit disk by parity. The polynomial modulo 27 is 26 at t divisible
by 3 and 9 at every unit. Hence v₃(F(t)) is exactly 0 for nonunits
and 2 for units throughout Z₃, and this deformation has **no 3-adic
zero**. This is stronger than the single-point assertion, but does
not transfer by itself to other q.

## Exact replay (Node)

```js
const calc = (q,primes,t)=>{
const n=q+1,N=1<<n, mod=(x,p)=>((x%p)+p)%p;
function need(z,msg){if(!z)throw Error(msg);}
const inv=Array(q).fill(0);for(let j=1;j<q;j++)for(let k=1;k<q;k++)if(j*k%q===1){inv[j]=k;break;}
const V=Array.from({length:q},(_,i)=>[1,i]).concat([[0,1]]);
const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
const C=V.map(([a,b])=>Int8Array.from(V.map(([c,d])=>{const x=mod(a*d-b*c,q);return x===0?0:sq.has(x)?1:-1;})));
const grp=[];
for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
 if((a||b||c||d)!==1||mod(a*d-b*c,q)===0)continue;
 grp.push(V.map(([x,y])=>{const u=mod(a*x+b*y,q),v=mod(c*x+d*y,q);return u?v*inv[u]%q:q;}));
}
need(grp.length===q*(q*q-1),"PGL order");
const covered=new Uint8Array(N), reps=[];
for(let m=0;m<N;m++)if(!covered[m]){
 let size=0;for(const g of grp){let dest=0,s=m;while(s){const b=s&-s;dest|=1<<g[31-Math.clz32(b)];s^=b;}if(!covered[dest]){covered[dest]=1;size++;}const co=(N-1)^dest;if(!covered[co]){covered[co]=1;size++;}}
 need(size>0&&(2*grp.length)%size===0,"orbit");reps.push([m,size]);
}
need(reps.reduce((s,[m,c])=>s+c,0)===N,"partition");
let sum=0n, uncompressed=0n;
const bit=Array.from({length:N},(_,s)=>s.toString(2).replaceAll("0","").length);
const sign=new Int8Array(n), x=new Int16Array(n),y=new Int16Array(n);
const width=2*n+3,shift=n+1;
const tables=primes.map(p=>Int32Array.from({length:width*width},(_,i)=>mod((Math.floor(i/width)-shift)*(i%width-shift),p)));
function orbitValue(m){
 let sum=0n; sign.fill(1);
 for(let j=0;j<n;j++){x[j]=(m>>j&1)?0:t;y[j]=(m>>j&1)?-t:0;for(let i=0;i<n;i++)if(m>>i&1)x[j]+=C[i][j];else y[j]+=C[i][j];}
 const idx=new Int16Array(n);
 for(let s=0;s<N/2;s++){
  if(s){const i=31-Math.clz32(s&-s),delta=-2*sign[i];sign[i]=-sign[i];
   if(m>>i&1){for(let j=0;j<n;j++)x[j]+=delta*C[i][j];y[i]-=t*delta;}
   else{for(let j=0;j<n;j++)y[j]+=delta*C[i][j];x[i]+=t*delta;}}
  let j=0;for(;j<n&&x[j]&&y[j];j++)idx[j]=(x[j]+shift)*width+(y[j]+shift);
  if(j<n)continue;
  let term=1n;for(let i=0;i<n;i++)term*=BigInt(x[i]*y[i]); sum+=term;
 }
 return bit[m]%2?-2n*sum:2n*sum;
}
for(const [m,s] of reps) sum+=BigInt(s)*orbitValue(m);
if(q===5&&t===1){for(let m=0;m<N;m++)uncompressed+=orbitValue(m);
 need(sum===uncompressed&&sum===-46080n,"direct and PGL q=5");}
return {q,group:grp.length,orbits:reps.length,permanent:String(sum),residues:primes.map(p=>Number((sum%BigInt(p)+BigInt(p))%BigInt(p)))};
};
const out = ["63325382039998300160","-78279270262615572480","266559512811656970240","-282287875464143831040","220414480270441316352","-75983486736824008704","12840160663921754112","-1059971712172425216","29297483754504192","22488448761856"].map(BigInt);
const F=t=>[...out].reverse().reduce((a,b)=>a*t*t+b,0n);
for(let k=0;k<=10;k++){
 const r=calc(17,[27,101,103],k);
 if(r.orbits!==64 || BigInt(r.permanent)!==F(BigInt(k))) throw Error("exact evaluation "+k);
}
if(BigInt(calc(17,[27,101,103],-3).permanent)!==F(3n)) throw Error("parity");
const binom=(n,j)=>{if(j>n)return 0n;let b=1n;for(let k=1;k<=j;k++)b=b*BigInt(n+1-k)/BigInt(k);return b;};
const jet=Array.from({length:19},(_,k)=>out.reduce((a,b,i)=>a+b*binom(2*i,k),0n)*3n**BigInt(k));
if(jet[1]!==1077434163781863211008n || jet[1]/81n%3n!==2n || jet.slice(2).some(x=>x%243n!==0n))throw Error("jet");
const mod=(x,m)=>(x%m+m)%m;
for(let t=0n;t<27n;t++)if(mod(F(t),27n)!==(t%3n===0n?26n:9n))throw Error("valuation profile");
console.log("Exact marked polynomial, extra evaluations, and 3-adic jet agree");
```
