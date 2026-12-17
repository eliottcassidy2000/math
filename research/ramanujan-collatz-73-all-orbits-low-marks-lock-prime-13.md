# The length-73 square candidate is absent on every 5/13 Pell orbit

The [stationary-prime audit on the named corridor ray](https://github.com/eliottcassidy2000/math/blob/221a23e89d48647e014239f14080577464347299/research/collatz-71-cylinders-first-square-rival-address-and-responsive-root.md) rejects the second 71-word followed by EO because its source is 8 mod 13 there. In fact the same veto holds on **every integral 5/13 double-chord ray** of branch 12, not just an oriented or specially stepped representative. None of the deep ternary digits or the depth-64 continuation is needed.

The two square chords imply the integral norm X²−125995 Y²=−2281206375 with X=27875a and Y=80b. On this norm, the small seed marks
`x≡59 mod 64,quad x≡20 mod 27`
force **x≡11 mod 13**. These are both consequences of the original branch-12 progression and therefore hold on both join cylinders. For the length-73 source
`R=(295147905179352825856 x−295902561189381223373)/328256967394537077627`,
this gives R≡8 mod 13. Dropping either the mod‑64 test or lowering the ternary precision to mod 9 lets the reduced orbit board admit square residues again, so the tiny two-mark certificate is doing real work. This gives the all-orbit obstruction for this named extension, not an all-orbit exclusion of arbitrary inverse words through length 80.

## How the low marks retain the orbit

Use the complete list of sixteen representatives in the [signed compatibility-graph census](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md). One signed point per root class suffices; the same primitive root class differs by a norm-one unit. The overall sign is immaterial for a seed expressed using X². For the seed identity
`32X²=27875²(85+113x)`,
the condition x=59 mod 64 depends on **X mod 2 only**. Imposing x=20 mod 27 uses X mod 27. Thus run all sixteen orbits mod **2·27·13=702**. Each period is exactly 12. Four roots retain two phases each; twelve retain none. The eight phases all have the same seed mod 13. There is no step restricted by an arbitrary high-precision Pell stride.

The same necessary low seed marks, with the already required Y=0 mod 16 and the known 13-bit branch mark, also force x=38 mod 41 and x=0 mod 97 across all integral rays. They do not fix x at 47 or 59: reduction at 47 gives the set {11,24}; 59 gives ten values on this reduced board. A bank calibrated to one ray cannot in general be promoted to all rays by copying its rows.

## Replay

Use `census, unit, mul, mod` from the compatibility-graph note, including the exact signed convergent census of its `5,13` row.
```js
const t=census.find(x=>x.name==="5,13"),u=unit(t.D),a=t.a;
const base=1019n+512n*3n**14n*12n;
const [F,G,H]=[295147905179352825856n,-295902561189381223373n,328256967394537077627n];
const inv=(x,p)=>{for(let i=1n;i<p;i++)if(mod(x*i,p)===1n)return i;throw Error("unit");};
const P=t.tab.flatMap(({d,states})=>states.filter(s=>s.hits.length).map(s=>s.hits[0].slice(1).map(x=>x*d)));
if(P.length!==16)throw Error("orbit representatives");
function scan(p,q,h,needY){
 const m=p*q*h,i=inv(a,p),j=inv(113n,p),prefix=a*a*(85n+113n*base);
 let S=new Set,c=0,period=new Set;
 for(const v of P){
  let o=v.map(x=>mod(x,m)),w=o,k=0;
  do{
   const [X,Y]=w,n=32n*X*X-prefix;
   if((!needY||Y%16n===0n)&&n%q===0n&&(h===1n||n%(32n*h)===0n)){
    const R=mod(X*i,p),x=mod((32n*R*R-85n)*j,p);
    S.add(Number(x));c++;
   }
   w=mul(w,u,t.D,m);k++;
  }while(w.join()!==o.join());
  period.add(k);
 }
 return [[...S].sort((x,y)=>x-y),c,[...period]];
}
const A=scan(13n,27n,2n,false);
if(JSON.stringify(A)!=="[[11],8,[12]]"||mod((11n*F+G)*inv(H,13n),13n)!==8n)throw Error("fixed odd phase");
if(String(scan(13n,9n,2n,false)[0])!=="0,11,12"||
   String(scan(13n,27n,1n,false)[0])!=="0,11")throw Error("loss of marks");
for(const [p,V] of [[41n,"38"],[97n,"0"],[47n,"11,24"]])
 if(String(scan(p,27n,256n,true)[0])!==V)throw Error("stronger board");
```
