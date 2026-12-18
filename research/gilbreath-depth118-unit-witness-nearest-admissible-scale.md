# The unit-residual Gilbreath layout survives re-sieving at cost 63

The [full four-mark minimax](./gilbreath-depth118-full-four-mark-bank-unit-residual.md) found outputs (1,0,0,0) at offsets (6,26,30,54) scaled by the integer a=41538374868278621028243970633760768. The scale a itself is vetoed by primes 3,5,7,11,29 in the [exact four-append register](./gilbreath-launch-minimal-missing-residue-register.md). But a+8 passes every active prime and gives outputs **(63,32,16,8)**.

For this same layout, 63 is the exact optimum over **all congruentially admissible integer scales**. The full rational sign sweep clips each affine chart by the four inequalities driver≤63. Every resulting interval is inside [a−31/4,a+8], so integers with cost at most 63 are among a−7,…,a+8. Each except the last is vetoed by at least one stored missing set. At the last, the exact old tape and the scale produce the displayed tuple. This is a simultaneous check on the marked scale, the output budget and the full four-append sieve, not an extrapolation from unscaled offsets.

It does not make the labels consecutive primes; congruential admissibility is strictly weaker. Nor is this an optimization over other layouts after re-sieving. It does establish that the near-collapse survives the actual offset congruence gate on the named tape without leaving the small integer budget regime.

```js
const G=[332306998946228968225951765070086145n,166153499473114484112975882535043073n,249230249209671726169463823802564609n,207691874341393105141219853168803841n];
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b){[a,b]=[b,a%b]}return abs(a)}
function r(n,d=1n){if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const str=([n,d])=>n+'/'+d;
const evalL=([a,b],q)=>r(a*q[1]+b*q[0],q[1]);
function solve(o){
 const h=o.length;let x=o.map((v,i)=>BigInt(v-(o[i-1]||0))/2n),c=[];
 while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>abs(v-x[i]));}
 let q=r(0n),best=null,ibest=null,pieces=0, intervals=[];
 for(;;){
  let next=null, a=G.map(g=>[g,0n]), out=[];
  const gate=([a,b],[c,d])=>{
   const A=a-c,B=b-d,S=A*q[1]+B*q[0],sg= S<0n||(S===0n&&B<0n)?-1n:1n;
   if(B){const cut=r(-A,B);if(cmp(cut,q)>0n&&(next===null||cmp(cut,next)<0n))next=cut}
   return [sg*A,sg*B];
  }
  for(let t=0;t<h+3;t++){
   const z=Array(4).fill(null);
   if(t<h)z[0]=gate(a[0],[0n,c[t]]);
   for(let j=1;j<4;j++)if(a[j-1]&&a[j])z[j]=gate(a[j-1],a[j]);
   if(t>=h-1)out.push(z[t-h+1]);
   a=z;
  }
  pieces++;
  function hit(p,int){
   if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   const w=out.map(a=>evalL(a,p)).reduce((u,v)=>cmp(u,v)>0n?u:v);
   const old=int?ibest:best;
   if(old===null||cmp(w,old[1])<0n){if(int)ibest=[p,w];else best=[p,w];}
  }
  function consider(p){if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   hit(p,false);const n=p[0]/p[1];hit(r(n),true);hit(r(n+1n),true);
  }
  let lo=q,hi=next;
for(const [A,B] of out){if(!B){if(A>63n){hi=r(-1n);break;}}else {const p=r(63n-A,B);if(B>0n){if(!hi||cmp(p,hi)<0n)hi=p;}else if(cmp(p,lo)>0n)lo=p;}}
if(hi&&cmp(lo,hi)<=0n)intervals.push([lo,hi]); 
consider(q);if(next)consider(next);
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if(out[i][1]!==out[j][1])consider(r(out[j][0]-out[i][0],out[i][1]-out[j][1]));
  if(!next)break;q=next;
 }
 return {intervals};
}
const P=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>P.every(([p,m])=>(Number(2n*G[0]%BigInt(p))+j)%p!==m));

const a=41538374868278621028243970633760768n,o=[6,26,30,54];
const Q=P.concat([[37,1,9],[41,5,6,38],[47,14,30,40,41]]);
const veto=t=>Q.filter(([p,...z])=>z.every(m=>o.some(i=>Number((2n*G[0]+BigInt(i)*t)%BigInt(p))===m))).map(x=>x[0]);
const w=solve(o).intervals;
if(w[0][0].join()!==(4n*a-31n)+",4"||w.at(-1)[1].join()!==(a+8n)+",1")throw Error("interval span");
for(let j=-7;j<=7;j++)if(!veto(a+BigInt(j)).length)throw Error("missing veto");
if(veto(a).join()!=="3,5,7,11,29"||veto(a+8n).length)throw Error("sieve");
let v=G.slice(), out=[],s=a+8n;
for(let t=0;t<=6;t++){let z=Array(4).fill(null);
 if(t<4)z[0]=abs(v[0]-[3n,7n,1n,1n][t]*s);
 for(let j=1;j<4;j++)if(v[j-1]!==null&&v[j]!==null)z[j]=abs(v[j-1]-v[j]);
 if(t>=3)out.push(z[t-3]);
 v=z;
}
if(out.join()!=="63,32,16,8")throw Error("drivers");

```
