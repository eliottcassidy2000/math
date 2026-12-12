# Word-start and distinct-start counts diverge in the gap-16 witness bank

Use the [80 depth-99 gap-16 words](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4) and [Hadamard's skipped-prime first-order ledger](https://github.com/eliottcassidy2000/math/commit/a559aec53821c4dedab7a4187fee8fb4f232648b). A start can realize more than one marked word if it has extra primes; one should not count these as separate starts. Here is the complete first overlap layer.

There are 3,912 distinct admissible 102-site extensions of the 101-site bank:
```
number of full witness words contained:   1      2     3
number of extensions:                  3728   168    16
```
Thus the 4,112 word-plus-one-site extensions contain 200 redundant incidences. The 16 triple extensions are why simply subtracting pair intersections does not give the correct first-order answer.

## Conditional counting consequences

Let A(X) count all marked (word,start) pairs, M(X) count their distinct starts, and C(X) count starts where the marked sites really are an entire consecutive block of primes. For this finite window, assume the usual Hardy–Littlewood asymptotics for the relevant 101-, 102-, and 103-site patterns (no extra error precision assumed).

For each extension H above, write n(H) for the number of witness words it contains, and let S(H) be the singular series. Then as X tends to infinity,
```
(A-M)/A  ~  [sum_H (n(H)-1) S(H) / sum_words S(word)] / log X
(M-C)/A  ~  [sum_H S(H)          / sum_words S(word)] / log X .
```
The constants are about **10.19** and **245.04**, respectively. In comparison (A-C)/A has constant about **255.23**. Replacing A by M in the denominator of the second ratio leaves its leading constant unchanged. To prove these formulas, at a start with exactly 102 primes in the span there is exactly one actual set H. It contributes n(H)-1 to the first numerator and one to the second. Any marked start with at least 103 primes is bounded by a finite sum of 103-site counts, hence contributes only O(X/log^103 X) to these fixed-family counts. At 101 primes there is no discrepancy.

## The second factorial moment on a fixed word

Let B be the number of skipped primes after conditioning on a marked occurrence of that word. If J_1 is the sum of its one-site singular-series ratios and J_2 is the sum of its unordered two-site ratios, Hardy–Littlewood gives
```
E[B] ~ J_1/log X,       E[binom(B,2)] ~ J_2/(log X)^2 .
```
Across all 80 words the limiting ratio E[B(B-1)]/E[B]^2 lies between 0.9732 and 0.9740 (the exact product values fall within the conservative interval [0.972,0.975]). Thus the first two factorial moments are slightly below the Poisson relation, even after accounting for local arithmetic correlations, and this does not rely on an independence model. Averaged over marked **word-start pairs**, the second factorial moment divided by 2 has leading coefficient about 31,715 / (log X)^2. These are moment asymptotics, not a second-order expansion of the no-extra-prime probability or an assertion of any actual occurrence.

## Exact and numerical parts

For any set of fixed size h, the product W(H)=product_(p<=946) (p-|H mod p|) is integral. Relative to size 101, conversion to singular series only multiplies by a universal positive constant, since for p>946 all sites are distinct. All counts above and all sums of W use BigInt; any decimal series comparison uses the universal tail through 200,000. For h=101+a, a=1,2, the omitted absolute logarithm is bounded by a(101+a)/(200000-101-a): use -log(1-u)<=u/(1-u), -log(1-u)>=u, and compare the remaining positive sum with the integral over all integers, not just primes. The rounding here is at this conservative tolerance and does not affect the factorial-moment inequality.

## Replay

Pass the linked witness bank's Markdown document as string `source` to the code below to extract its 80 words. It evaluates explicitly the 102-site and 103-site local products from the 101-site residue tables. Zero local products contribute zero without any hypothesis.

```js

function study(words){
 const q=[];for(let n=2;n<=200000;n++)if(q.every(p=>p*p>n||n%p))q.push(n);
 const P=q.filter(p=>p<=946),rnorm=h=>Math.exp(q.reduce((s,p)=>{
  const a=h-101;
  return s-a*Math.log1p(-1/p)+(p>946?Math.log1p(-a/(p-101)):0);
 },0));
 const one=new Map(),counts={},base=[],Sall={W:0n,H:0n,R:0n,E:0n,B:0n};
 for(const [i,w] of words.entries()){
  const S=[0];for(const g of w)S.push(S.at(-1)+2*Number(g));
  const Sp=new Set(S),U=Array.from({length:472},(_,j)=>2+2*j).filter(x=>!Sp.has(x));
  const X=P.map(p=>{const g=new Set(S.map(x=>x%p));return [p,g,p-g.size];});
  const W=X.reduce((v,[p,g,h])=>v*BigInt(h),1n);
  let W1=0n,W2=0n;
  const E=[];
  for(const x of U){
   let Z=1n;for(const [p,g,h] of X){const k=h-Number(!g.has(x%p));if(!k){Z=0n;break;}Z*=BigInt(k);}
   if(!Z)continue;
   E.push(x);W1+=Z;
   const key=[...S,x].sort((a,b)=>a-b).join(',');
   if(!one.has(key))one.set(key,{n:0,Z,i});
   const t=one.get(key);if(t.Z!==Z)throw Error("common 102 weight");
   t.n++;
  }
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
   let Z=1n;const x=E[i],y=E[j];
   for(const [p,g,h] of X){
    const a=x%p,b=y%p,k=h-Number(!g.has(a))-Number(a!==b&&!g.has(b));
    if(!k){Z=0n;break;}Z*=BigInt(k);
   }
   W2+=Z;
  }
  base.push({i,W,W1,W2});
  Sall.W+=W;Sall.E+=W1;Sall.B+=W2;
 }
 for(const [key,{n,Z}] of one){
  if(!counts[n])counts[n]=0;
  counts[n]++;
  Sall.H+=Z;Sall.R+=BigInt(n-1)*Z;
 }
 if(Sall.E!==Sall.H+Sall.R)throw Error("identity");
 const ratio=(a,b)=>Number((a*10n**14n)/b)/1e14;
 const f=rnorm(102),g=rnorm(103);
 const v=base.map(({i,W,W1,W2})=>[i,ratio(W1,W)*f,ratio(W2,W)*g]);
 return {counts,f,g,wordPenalty:ratio(Sall.E,Sall.W)*f,
         startPenalty:ratio(Sall.H,Sall.W)*f,
         duplication:ratio(Sall.R,Sall.W)*f,
         pairAvg:ratio(Sall.B,Sall.W)*g,
         clustering:[Math.min(...v.map(([,a,b])=>2*b/a**2)),Math.max(...v.map(([,a,b])=>2*b/a**2))],
         extreme:v.filter(([i])=>{
           const W=base[i].W;
           return base.every(x=>W>=x.W)||base.every(x=>W<=x.W);
         }), witnesses:[...one.values()].filter(x=>x.n===Math.max(...Object.keys(counts).map(Number))).length};
}
const words=[...source.matchAll(/"([1-8]{100})"/g)].map(m=>m[1]);
console.log(study(words));

```
