# A smaller composite ceiling for 21–23 whole-site erasures

For the [100-panel whole-site frontier](gilbreath-composite-site-all-whole-erasure-frontier.md), the optimal adaptive attempts at s=21,22,23 are 10+s. These budgets can all be attained with ceiling **11,468,047**, improving the previous 12,817,229 upper bound. No sharp modulus claim is made.

The 21 common sites of the two overlapping 25-site panels split into 15 strong sites and six weak sites. A strong site certifies both at or below the new ceiling. The weak sites are 435577, 435619, 435623, 435637, 435641 and 435647.

There is a directional two-report law on the weak sites. At any first successful weak site use M1=17·31·47·463=11,468,047. It certifies A alone. At any different second successful weak site use M2=3·31·47·463=2,023,773. It rejects all B alternatives surviving the first report. The rule works for all thirty ordered pairs. The proof concerns the planted transcript: other successful non-planted answers may simply reject that transcript, as in the original model.

Try strong sites until one succeeds or all are erased. In the latter case try weak sites at M1 for the first success. After it, try the remaining weak sites at M2 or a B-exclusive site at its individually certifying modulus M1. If a first weak site succeeded, A is certified, and erasing every remaining weak and B-exclusive site as well as all strong sites would cost 15+5+4=24 erasures. If instead every common site is erased, at most two more erasures remain; each exclusive shore has four sites, so one success in each suffices. Thus at most two successes are needed in the overlap block. The eight isolated blocks each need only one success, using the prior 25-site certificates at moduli ≤59.

## Exact verification

Use the 100-panel generator and [factor-pool setup](gilbreath-composite-site-all-whole-erasure-frontier.md) up to defining A and B2 but before defining both. Append:
```js
const M1=17*31*47*463,M2=3*31*47*463;
const common=A.S.filter(x=>B2.S.includes(x));
const weak=common.filter(x=>solveBlock([A,B2],x)>BigInt(M1));
const cut=(r,x,m)=>{
 const i=r.S.indexOf(x);
 return r.bad.map(O=>O.some(y=>{
  let a=x-O[i]+y,b=m;
  while(b)[a,b]=[b,a%b];
  return a>1;
 }));
};
if(M1!==11468047||M2!==2023773||weak.join()!=="435577,435619,435623,435637,435641,435647")
 throw Error("weak sites");
for(const x of weak){
 if(!cut(A,x,M1).every(Boolean))throw Error("first A report");
 const p=cut(B2,x,M1);
 for(const y of weak)if(x!==y)
  if(!cut(B2,y,M2).every((v,i)=>v||p[i]))throw Error("pair");
}
```

Weak reports that cannot individually certify the later panel can still help at an optimal attempt budget. The individually certifying site order statistic is therefore not a sharp test for the high-erasure modulus.
