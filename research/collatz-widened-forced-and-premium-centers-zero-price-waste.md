# No price is lost at forced or premium centers, at any widening

**Result.** In the [widened distance-192 grouped center problem](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), on both rails and at every genuine widening D=4^h, an optimal-length distance bank can keep **every positive-price product** at the forced centers and at every other center whose inventory price exceeds four. In fact the same fixed read vector DX works at all widths. It lies on the cut's minimum-price face (1872D), so this does not trade the savings for a higher price elsewhere. This answers the forced-and-bonus fill question raised in [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797401308263439) after the [common slope calculation](https://github.com/eliottcassidy2000/math/blob/8b1e5483ed2eef643713810c314448be37e1fcb5/research/collatz-widened-center-cut-common-rational-slope.md).

What remains is selecting the additional centers of price four jointly with the zero-price product requirements. This theorem does not claim that the selected bank attains the lower bound on the total center count.

## Certificate

X is the reference rank-30 vector in the original source. Its sum is 888, its distance is 192 (verify all 1023 nonzero cuts), and its total price is 1872. It uses all 72 mask-584 products. Its stock requirements are within the base board on both rails. The [exact stock dilation theorem](https://github.com/eliottcassidy2000/math/blob/195a7eaf1415b19946020919f05a50891bae9457/research/collatz-widened-moving-root-exact-stock-dilation.md) makes DX feasible at every genuine widening.

It suffices to compare the complete forced-plus-premium positive-price inventories mask by mask with DX. Once each fits, keep every specified product and fill the remaining demand from unselected stock of that mask. Distinct masks never compete for a product. Centers may of course compete for the *number of addresses*, which is why the total-center question remains.

For the comparison, sweep the half-open strips in center coordinate P/n. In a strip with constant masks, each denominator lattice has periodic residues t/n modulo one. At each residue retain the whole list of active masks if it includes the anchor, or if its price is over four. For each published price mask, count its occurrences in the retained lists. For an interval [L,H) the count for residue r is ceil(H−r)−ceil(L−r), differing from H−L by less than one. Thus a 15-region priced sweep gives an explicit linear rate plus an error bounded by the number of contributing residue incidences, on either rail. Checking the resulting rational inequalities at D=65,536 suffices for all larger D, and eight exact floor-sum checks cover the smaller powers of four.

The tight mask is 9. The combined rate for it is 33.8351648… per widening unit versus budget 34. Its spare counts on both rails at D=1,4,16,64,256,1024,4096,16384 are respectively **0, 0, 2, 9, 42, 168, 675, 2700**. This explains why checking only aggregate price would not establish fill feasibility.

## Replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const weights=[[1,12],[2,4],[4,9],[8,8],[16,5],[32,14],[64,7],[128,14],[146,7],[256,8],[383,3],[512,11],[520,2],[778,2],[779,5],[783,1],[957,1]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inactive=new Set([4,16,18,32,64]);
const cost=a=>prices.get(a)??0;


const lcm=(a,b)=>a/gcd(a,b)*b;
const Q=Z.reduce((q,[a,b])=>lcm(q,242*a),1);
function intervals(neg){
 const s=neg?-1:1,M=neg?1536*242*2000-373421865-12:373421865;
 const by=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
  let [a,b,d]=Z[i];if(j*a>=31*b){if(j*a===31*b)throw Error('cap equality');continue;}
  const n=j*a*242/b,lo=(Q/(242*a))*((neg?12*(a-b)-d:d)-s*b),hi=lo+(Q/(242*a))*12*b,c=(Q/(242*a))*s*b;
  const ev=by.get(n)??[];ev.push([lo,c,1<<i],[hi,c,1<<i]);by.set(n,ev);
 }
 const es=[]; for(const [n,ev] of by)for(const [a,c,bit] of ev)es.push([a,c,n,bit]);
 es.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);let minD=1;
 for(let i=1;i<es.length;i++)if(es[i][0]>es[i-1][0]) minD=Math.max(minD,Math.ceil((es[i-1][1]-es[i][1])/(es[i][0]-es[i-1][0])));
 const mask=new Map(), out=[];
 for(let i=0;i<es.length;i++){
  const [a,c,n,bit]=es[i];mask.set(n,(mask.get(n)??0)^bit);
  if(i+1===es.length) break;
  const [b,d]=es[i+1];if(a===b&&c===d)continue;
  const active=[...mask].filter(([n,m])=>cost(m)>0||(m===584&&n===4752));
  if(active.length)out.push({a,c,b,d,active});
 }
 return {out,Q,minD,M}
}
const tight=(neg)=>{
 const {out,Q}=intervals(neg);const B=new Map();
 for(const {a,b,active} of out){
  const G=new Map();
  for(const [n,m] of active)for(let t=0;t<n;t++){let g=gcd(t,n),key=t/g+'/'+n/g;const r=G.get(key)??[];r.push(m);G.set(key,r);}
  for(const ms of G.values()){
    if(!ms.includes(584)&&ms.reduce((s,m)=>s+cost(m),0)<=4)continue;
    for(const m of ms)if(cost(m)>0){const [u,e]=B.get(m)??[0,0];B.set(m,[u+(b-a),e+1]);}
  }
 }
 return [...B].sort((a,b)=>a[0]-b[0]).map(([m,[u,e]])=>[m,u,e,X[A.indexOf(m)],Math.ceil(e/(X[A.indexOf(m)]-u/Q))]);
}

function exactBurden(neg,Ds){
 const {out,Q,M}=intervals(neg), q=BigInt(Q), result=Ds.map(D=>[D,new Map(),new Map()]);
 const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
 for(const {a,c,b,d,active} of out){
  const G=new Map();
  for(const [n,m] of active)for(let t=0;t<n;t++){let g=gcd(t,n),key=t/g+'/'+n/g;const r=G.get(key)??[t/g,n/g,[]];r[2].push(m);G.set(key,r);}
  for(const [t,n,ms] of G.values()){
   const f=ms.includes(584);if(!f&&ms.reduce((s,m)=>s+cost(m),0)<=4)continue;
   const den=q*BigInt(n), T=q*BigInt(t), A0=BigInt(M*(Q/242)+a)*BigInt(n), B0=BigInt(M*(Q/242)+b)*BigInt(n);
   for(const rec of result){let D=BigInt(rec[0]);const N=Number(ceil(B0*D+BigInt(d*n)-T,den)-ceil(A0*D+BigInt(c*n)-T,den));for(const m of ms)if(cost(m)>0){const B=rec[f?1:2];B.set(m,(B.get(m)??0)+N);}}
  }
 }
 return result.map(([D,B,C])=>[D,...[B,C,new Map([...B].map(([m,k])=>[m,k+(C.get(m)??0)]).concat([...C].filter(([m])=>!B.has(m))))].map(b=>[...b].filter(([m,u])=>u>D*X[A.indexOf(m)]).map(([m,u])=>[m,u-D*X[A.indexOf(m)]])),X[A.indexOf(9)]*D-(B.get(9)??0)-(C.get(9)??0)]);
}function groups(neg,D) {
const M=neg?1536*242*2000-373421865-12:373421865,s=neg?-1:1;
const m=Z.map(([a,b,d])=>D*(a*M+(neg?12*(a-b)-d:d))/b+(1-D)*s);
const G=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++)for(let P=j*m[i];P<j*(m[i]+12*D)&&P<31*m[0];P++){
  const n=j*Z[i][0]*242/Z[i][1],old=G.get(P)??[0,n];
  if(old[1]!==n)throw Error("different slopes overlap");
  old[0]|=1<<i;G.set(P,old);
}
const anchor=new Set([...G].filter(([P,[mask]])=>mask===584).map(([P])=>P));
 if(anchor.size!==72*D)throw Error('forced anchor stock');
const groups=new Map(), base=new Map();
for(const [P,[mask,n]] of G){
 const g=gcd(P,n),key=[P/g,n/g].join("/");
 if(!Number.isSafeInteger(P*4752))throw Error('integer width');
 if(anchor.has(P*4752/n))base.set(mask,(base.get(mask)??0)+1);
 else {
  const r=groups.get(key)??new Map();
  r.set(mask,(r.get(mask)??0)+1);groups.set(key,r);
 }
}
let seeded=0, bonus=0,bonusCount=0;
for(const [a,k] of base)seeded+=cost(a)*k;
const Type=new Map();
for(const r of groups.values()){
 const c=[...r].reduce((t,[a,k])=>t+cost(a)*k,0);
 bonus+=Math.max(0,c-4);bonusCount+=Number(c>4);
 const key=A.map(a=>r.get(a)??0).join(",");
 Type.set(key,(Type.get(key)??0)+1);
}
return {D,neg,m,centers:groups.size,seeded,bonus,bonusCount,base:A.map(a=>base.get(a)??0),types:[...Type].map(([k,n])=>[k.split(",").map(Number),n]),A,price:A.map(cost)}
}

if(X.reduce((s,x)=>s+x,0)!==888||X.reduce((s,x,i)=>s+x*cost(A[i]),0)!==1872||X[A.indexOf(584)]!==72)throw Error("face totals");
for(let v=1;v<1024;v++)if(X.reduce((s,x,i)=>s+x*dot(A[i],v),0)<192)throw Error("distance");
for(const neg of [0,1]){
 const G=groups(neg,1), cap=G.base.slice();
 for(const [t,k] of G.types)t.forEach((u,i)=>cap[i]+=k*u);
 if(X.some((x,i)=>x>cap[i]))throw Error("stock");
 const q=BigInt(intervals(neg).Q);
 for(const [m,u,e,x] of tight(neg))if((q*BigInt(x)-BigInt(u))*65536n<q*BigInt(e))throw Error("large D mask "+m);
 for(const [D,a,b,c,slack] of exactBurden(neg,[1,4,16,64,256,1024,4096,16384])){
   if(a.length||b.length||c.length||slack<0)throw Error("finite D "+D);
   console.log({neg,D,mask9Slack:slack});
 }
}
```
