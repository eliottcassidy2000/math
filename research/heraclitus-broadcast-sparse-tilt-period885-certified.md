# A 885-level sparse tilt panel and an exact bounded scheduling optimum

[Hardy's eight-level panel](https://github.com/eliottcassidy2000/math/blob/923b37ea464cff91e36bc5f632ea735dfac6ebb3/research/hardy-broadcast-period-eight-sparse-tilt-witness.md) reduced the sufficient deterministic read base in the binary host with p=1/10, q=1/8 to 2^(3/8). An exact monotone dynamic program improves it to **2^(108/295)≈1.28886548**. The new word has 885 levels and 324 binary levels, returning above odds 3/2 without ever falling below 11/10. Among all periods through 1,600 that certify the *same start and floor*, no smaller binary fraction works.

Use R(z)=(5+35z)/(36+4z) and write the retained-degree k update as R(z)^k. The verifier below supplies the word (the lower run's s) and two independent certificates. The resulting sufficient cost is O(2^(108n/295)) physical earlier reads for a realizable history with root-to-next-read influence Θ(ρ^n), in the same sense as Hardy. This is not a reconstruction strategy or a bound on typical success.

## Dominance and controlled rounding

For each length h and count k of binary levels, keep the largest reachable odds with those parameters; smaller odds at the same state cannot lead to a better continuation or survive a floor that the larger odds violates. Both maps are increasing. An upward-rounded run gives upper bounds for every reachable state. Discarding an upward-rounded value below the floor is safe even if that state represents an undisclosed maximizing word. A downward-rounded run traces an actual witness guaranteed to stay above its certified rounded value. A path is accepted if it returns at least to its starting odds. Upward and downward runs both give best rate 324/885 in the stated interval. Their agreement proves the restricted optimum; it does not rule out another barrier, longer words, or non-level-homogeneous retained subtrees.

Direct replay of the chosen word rounds every step down using denominator 10^24. The minimum certified odds is >1.1339280 and its closing odds >1.5001930. Since R(11/10)=435/404>36/35, any of the repeated word's final prefixes starting with all favorable revealed leaves can supply enough side amplitude. Use only as many leaves from that panel as needed to approach the optimal side message from above, as in Hardy's proof; one reveal has error O(ρ^h) at height h, so summing the resulting spine-field errors has finite cost. The geometric sum of the sides' read budgets has the same exponential base as the panel.

There is a useful difference from [Cauchy's marked phase construction](https://github.com/eliottcassidy2000/math/blob/40b02122b23e6cefd7f27207ee29af2396c9c1ab/research/cauchy-rule30-zero-inheritance-phase-surjection.md): knowing only how many phase marks are chosen does not certify that their ordered composition is usable. Cauchy's locks make selected observations independent in their chosen order; this panel instead uses scalar dominance to compress all viable schedules of a given prefix length and cost to one maximal field. The dynamic program has a round-down witness and a round-up exclusion, rather than treating favorable isolated phases as if they necessarily glue.

```js
const D=1600,S=10n**24n,init=3n*S/2n,bar=11n*S/10n;
function step(x,k,up){
 if(!x)return 0n;
 let n=5n*S+35n*x,d=36n*S+4n*x;
 if(k===2){n*=n;d*=d;}
 return (S*n+(up?d-1n:0n))/d;
}
function run(up){
 let v=[init],parent=[null],best=null;
 for(let h=1;h<=D;h++){
  const w=[],p=new Uint8Array(h+1);
  for(let j=0;j<=h;j++){
   const x=j<h?step(v[j],1,up):0n, y=j?step(v[j-1],2,up):0n;
   if(x>=y){w[j]=x;p[j]=1;}else{w[j]=y;p[j]=2;}
   if(w[j]<bar)w[j]=0n;
  }
  parent.push(p);v=w;
  const j=w.findIndex(x=>x>=init);
  if(j>=0&&(!best||j*best.h<best.k*h))best={h,k:j};
 }
 let q=best.k,s="";
 for(let h=best.h;h>0;h--){let j=parent[h][q];s=j+s;q-=j-1;}
 return {...best,s};
}
const lo=run(false), hi=run(true);
for(const r of [lo,hi])if(r.h!==885||r.k!==324)throw Error(JSON.stringify(r));
let x=init,min=init;
for(const k of lo.s){x=step(x,Number(k),false);if(x<min)min=x;}
if(x!==1500193014847251934785185n||min!==1133928047589365147920395n)throw Error("barrier");
```
