# Exactly how much the eight optimal cube orders overlap

For the [optimal 72-form root cube](https://github.com/eliottcassidy2000/math/blob/23ab74c2cd3968ef11b6473338fd02d216f16888/research/euler-gilbreath-eight-lift-cube-grid.md), the eight admissible assignments need not have the same phase count. Use the wheel modulo 557940830126698960967415390 (all primes through 71), and keep one absolute starting phase, not its reflected image.

- 21345670: 32133024000 phases
- 23145670: 80289792000 phases
- 61345270: 15550920000 phases
- 63145270: 48201753600 phases
- 70426135: 32133024000 phases
- 70426315: 80289792000 phases
- 70526134: 15550920000 phases
- 70526314: 48201753600 phases

The densest two orders, 23145670 and its reflected order 70426315, have 80,289,792,000 phases each. The 4×2 grid has 152,285,184,000 phases for its unique order, but the *union* over the eight cube orders beats it: **205,962,768,000** phases. Exactly 88,838,560,800 allow one order, 102,492,205,200 allow two, and 14,632,002,000 allow four; none allows exactly three or more than four. The first four orders in the list and the last four form two disjoint banks (no phase admits a cross-bank pair). In each bank every triple overlap equals the common four-way overlap of 7,316,001,000. So taking three feasible orders forces the fourth, not merely another pairwise coincidence.

## Replay

For each chart order retain the sets of locally safe root residues. Intersect the sets for each selected bank of orders, then multiply the counts across primes by CRT. Summing the counts over j-element selections gives the binomial moments of the multiplicity. Descending binomial inversion gives the exact counts above.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71],
 C=[0,22,30,52,60,82], X=[0,420,798,1218,2478,2898,3276,3696];
const O="21345670 23145670 61345270 63145270 70426135 70426315 70526134 70526314".split(" ");
const A=O.map(a=>P.map(p=>{
 const U=new Set(X.flatMap((r,j)=>[...C,...[0,1,2].map(i=>10+30*i+2*((+a[j]>>i)&1))].map(x=>(p-(r+x)%p)%p)));
 return Array.from({length:p},(_,r)=>r).reduce((z,r)=>z|(U.has(r)?0n:1n<<BigInt(r)),0n);
}));
const wt=x=>x.toString(2).replace(/0/g,"").length, B=Array(9).fill(0n);
for(let J=1;J<256;J++){
 let v=1n;
 for(let k=0;k<P.length;k++){
  let z=(1n<<BigInt(P[k]))-1n;
  for(let j=0;j<8;j++)if(J>>j&1)z&=A[j][k];
  v*=BigInt(wt(z));
 }
 if((J&15)&&(J&240)&&v)throw Error("cross-bank overlap");
 if(wt(BigInt(J))>=3&&v&&v!==7316001000n)throw Error("closure");
 B[wt(BigInt(J))]+=v;
}
function choose(n,k){let v=1n;for(let j=0;j<k;j++)v=v*BigInt(n-j)/BigInt(j+1);return v;}
for(let j=8;j>=1;j--)for(let k=j+1;k<=8;k++)B[j]-=choose(k,j)*B[k];
if(B.join(",")!=="0,88838560800,102492205200,0,14632002000,0,0,0,0")throw Error(B);
```

This is the exact density before imposing composite guards on omitted sites. Neither the phase counts nor their comparison predicts occurrences of actual consecutive-prime runs.
