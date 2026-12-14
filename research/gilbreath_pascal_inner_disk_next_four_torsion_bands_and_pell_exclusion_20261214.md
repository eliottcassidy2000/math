# Two later inner disk four-torsion bands recur together, but the double-four band is absent

Let q=2^n≥1024, p=2q and D=R²−5q² for the open circular no-carry Pascal board. Use [Fermat's E+E-transpose Möbius reduction](https://github.com/eliottcassidy2000/math/blob/5bd2703a960c7b007fd2e206fd06feb589584e75/research/fermat_pascal_mobius_disk_angle_and_young_odd_torsion_20261214.md). Extending the Smith sweep through D≤80q finds the following complete list of *bands containing a factor 4*:

| D (integer, inclusive) | Nonunit Schur factors | Integer radii |
|---|---|---|
| 16q+21 through 16q+37 | 4 | none, by [Hardy's Pell exclusion](https://github.com/eliottcassidy2000/math/blob/d0575f923a3626ae1b4ae64edfaba9052083ee78/research/hardy_gilbreath_inner_disk_dyadic_pell_band_excluded_all_scales_20261214.md) |
| 32q+81 through 34q+97 | 4 | infinitely many dyadic scales |
| 64q+321 through 66q+353 | 4 | infinitely many dyadic scales, jointly with the preceding band |
| 68q+338 through 68q+388 | 4,4 | none, proved below |

The full table (33 changes of the Schur Smith profile, including its rank) is pinned in the replay. The integer-radius pair (q,R)=(1024,2297) realizes the first broad band; (2048,4594) realizes the second. This concerns only the specified inner Smith region, not torsion outside it or the marked prime sign.

## Why the table is uniform in q

A contact enters at D=(4k+2j)q+k²+j²+1 with j&k=0. In D≤80q, its linear level satisfies j+2k≤39, so the constant lies between 1 and 1522. Distinct linear slopes differ by at least two; for q≥1024 their order is exactly the lexicographic order of slope and constant. Fermat's range applies since floor(sqrt(2q))≥40. Thus a single exact sweep at q=1024 covers every later scale without sampling approximate radii.

## Why the two broad bands recur simultaneously

Put f_n={sqrt(5) 2^n}. If f_n lies in J=[27/64,11/16], take R=floor(sqrt(5) q)+8 for the first broad band and +15 for the second. Expanding D=2sqrt(5)q(M−f_n)+(M−f_n)² with M=8 or 15 proves both band inclusions for q≥65,536; the rational bounds 2.236067<sqrt(5)<2.236068 suffice at the two interval endpoints.

The doubling orbit of any irrational real visits J infinitely often. An eventual avoidance would forbid binary words 0111,1000,1001,1010, whose cylinders cover [7/16,11/16), and also 011011, whose cylinder is [27/64,28/64). Ignoring the last prohibition, the directed graph on three-bit states has only constant loops and one nonconstant recurrent component, the 3-cycle 011→110→101→011. Indeed 100 has no permitted successor, and the graph on the other states outside those three components is acyclic. The remaining forbidden word 011011 eliminates the three-cycle; then any infinite avoidance word is eventually constant. This contradicts irrationality. No normality or equidistribution claim about sqrt(5) is used.

## Excluding the narrow double-four band

Write R²=5q²+68q+c, 338≤c≤388. Modulo 2^12 (unchanged by q for n≥10) the only possible c are 345,353,356,361,369,377,385,388. Finite odd wheels exclude c=353 with primes 3,7; c=356 with 3,5,11,13,19,23,29,31,37; c=369 with 5,11,13; and c=388 with 3,5,7. The replay tests every exponent modulo the lcm of the orders.

For c in {345,361,377,385}, put X=5q+34 and K=5c−1156. Then X²−5R²=−K. Reduce X+R sqrt(5) by the positive unit U=9+4sqrt(5) into [sqrt(K),U sqrt(K)) and write the reduced pair as (X_0,Y_0). This is equivalent to X_0≥0 and X_0²<80K. The target X is 2 mod 4 and R is odd for n≥10, both invariant on the orbit. The replay enumerates every reduced pair and lifts its index bit by bit exactly as in the earlier −101 calculation.

For a surviving solution n≥64 the index k must satisfy X_k≡34 mod 2^64. Every admissible residue of k modulo 2^62 is either 0 or at least **1,235,544,977,080,873,337**. The zero residue occurs only for seed (34,19), c=361; the literal index 0 there gives q=0, so a positive solution in that class has k≥2^62. Since each admitted seed X_0 is at least 6, X_k≥6·8^k and X=5·2^n+34<6·2^n; hence n>3k.

For the opposite bound let alpha=X_0+Y_0 sqrt(5), beta=X_0−Y_0 sqrt(5). The nonzero positive form (alpha/10) U^k 2^(−n)−1=(68−beta U^(−k))/(10·2^n) is less than 16·2^(−n). Apply [the real Matveev bound, Bugeaud–Mignotte–Siksek Theorem 9.4](https://arxiv.org/pdf/math/0403046#page=16) with heights 12,3,2 and exponent bound n. For alpha/10 the primitive height is bounded using the integral polynomial 100Z²−20X_0 Z−K, positive root <51 and other root of absolute value <3. The resulting constant is below 10^14, giving (n−4)log 2<10^14(1+log n), which fails for n≥10^17. This contradicts the lifted index and n>3k. Exact square checks cover 10≤n<64.

Atlas moves: [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) keeps the next bit of the orbit index; [unit-quotient charts](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient) reduce to bounded Pell seeds; [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality) distinguishes a geometric cutoff from the prime-marked observer. The recurrence of actual integer radii is a statement about binary addresses of sqrt(5), not about Gilbreath's conjecture.

## Replay

```js
function smith(B){
 const A=B.map(r=>r.map(BigInt)),n=A.length,F=[];
 for(let t=0;t<n;t++){
  let i=t,j=t;while(i<n){j=t;while(j<n&&!A[i][j])j++;if(j<n)break;i++;}
  if(i===n)break;
  [A[i],A[t]]=[A[t],A[i]];for(let r=0;r<n;r++)[A[r][j],A[r][t]]=[A[r][t],A[r][j]];
  for(;;){
   let found=false;
   for(let r=t+1;r<n;r++)if(A[r][t]){
    let q=A[r][t]/A[t][t];for(let s=t;s<n;s++)A[r][s]-=q*A[t][s];
    if(A[r][t])[A[r],A[t]]=[A[t],A[r]];
    found=true;break;
   }
   if(found)continue;
   for(let s=t+1;s<n;s++)if(A[t][s]){
    let q=A[t][s]/A[t][t];for(let r=t;r<n;r++)A[r][s]-=q*A[r][t];
    if(A[t][s])for(let r=t;r<n;r++)[A[r][s],A[r][t]]=[A[r][t],A[r][s]];
    found=true;break;
   }
   if(found)continue;
   for(let r=t+1;r<n&&!found;r++)for(let s=t+1;s<n;s++)if(A[r][s]%A[t][t]){
    for(let l=t;l<n;l++)A[t][l]+=A[r][l];found=true;break;
   }
   if(!found)break;
  }
  F.push(Number(A[t][t]>0n?A[t][t]:-A[t][t]));
 }
 return F;
}

function transitions(q){
 const T=new Set([1]),out=[];let last="";
 for(let j=0;j<40;j++)for(let k=0;k<20;k++)if(!(j&k)){
   const x=(4*k+2*j)*q+k*k+j*j+1;if(x<=80*q)T.add(x);
 }
 for(const x of [...T].sort((a,b)=>a-b)){
  const m=Math.ceil(x/(2*q)),A=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>!(i&j)?
     +( (4*j+2*i)*q+i*i+j*j<x)+ +((4*i+2*j)*q+i*i+j*j<x):0));
  const g=smith(A),key=g.join();
  if(key!==last){out.push([Math.floor(x/q),x%q,g.filter(v=>v>1),g.length]);last=key;}
 }
 return out;
}
const expected=[[0,1,[2],1],[2,2,[],2],[4,2,[2,2],2],[4,5,[],2],[8,6,[],4],[10,6,[2,2],4],[12,18,[],4],[16,21,[4],5],[16,38,[],6],[20,26,[],8],[22,26,[2,2],8],[24,30,[2,2,2,2],8],[24,69,[2,2],8],[28,74,[],8],[32,81,[4],9],[34,98,[],10],[36,154,[],12],[40,126,[],14],[44,114,[],16],[46,114,[2,2],16],[48,118,[2,2,2,2],16],[50,126,[2,2,2,2,2,2],16],[52,282,[2,2,2,2],16],[56,350,[2,2],16],[60,306,[],16],[64,321,[4],17],[66,354,[2,2],18],[68,338,[4,4],18],[68,389,[2,2],18],[68,602,[],18],[72,406,[],20],[74,390,[],22],[76,626,[],24]];
for(const q of [1024,8192])if(JSON.stringify(transitions(q))!==JSON.stringify(expected))throw Error("table");
const lift=(cs)=>{
function sq(v){let x=1n<<BigInt((v.toString(2).length+1)>>1);while(true){const y=(x+v/x)>>1n;if(y>=x)return x;x=y;}}
const out=[];
for(const t of cs){
 const c=BigInt(t),K=5n*c-1156n,seeds=[];
 for(let X=0n;X<=300n;X++){
  const Z=X*X+K,Y=sq(Z/5n);if(5n*Y*Y!==Z)continue;
  // Reduced alpha< U*sqrt K iff X<4*sqrt(5K).
  if(X*X>=80n*K)continue;
  if((X&3n)!==2n||!(Y&1n))continue;
  let x=X,y=Y,a=9n,b=20n,u=4n,v=9n,j=0n;
  const M=1n<<64n;
  for(let z=0;z<62;z++){
    const bit=1n<<BigInt(z+2);
    if((x-34n)&bit){[x,y]=[(a*x+b*y)%M,(u*x+v*y)%M];j+=1n<<BigInt(z);}
    if((x-34n)&((bit<<1n)-1n))throw Error("precision");
    [a,b,u,v]=[(a*a+b*u)%M,(a*b+b*v)%M,(u*a+v*u)%M,(u*b+v*v)%M];
  }
  seeds.push([String(X),String(Y),String(j)]);
 }
 out.push([t,seeds]);
}
return out;
};
const candidates=[345,353,356,361,369,377,385,388];
if(JSON.stringify(lift(candidates))!==JSON.stringify([[345,[["6","11","3421821844863720317"],["166","75","3218519793639197989"]]],[353,[]],[356,[]],[361,[["14","13","4558848320772137833"],["34","19","0"],["74","35","2135185509449318314"],["134","61","2529338206633319659"]]],[369,[]],[377,[["54","27","1235544977080873337"]]],[385,[["26","17","3801774804777303258"],["106","49","2873593280718848502"]]],[388,[]]]))throw Error("lift");
const sq4096=new Set(Array.from({length:4096},(_,j)=>j*j%4096));
if(Array.from({length:51},(_,j)=>338+j).filter(c=>sq4096.has(c)).join()!=candidates.join())throw Error("candidates");
function gcd(a,b){return b?gcd(b,a%b):a;}
for(const [c,ps] of [[353,[3,7]],[356,[3,5,11,13,19,23,29,31,37]],[369,[5,11,13]],[388,[3,5,7]]]){
 let Q=1;const V=[];
 for(const p of ps){
  const S=new Set(Array.from({length:p},(_,j)=>j*j%p)),a=[];
  let x=1;do{a.push(S.has((5*x*x+68*x+c)%p));x=2*x%p;}while(x!==1);
  Q=Q*a.length/gcd(Q,a.length);V.push(a);
 }
 for(let n=0;n<Q;n++)if(V.every(a=>a[n%a.length]))throw Error("odd wheel");
}
function sq(v){let x=1n<<BigInt((v.toString(2).length+1)>>1);while(true){const y=(x+v/x)>>1n;if(y>=x)return x;x=y;}}
for(let n=10;n<64;n++){const q=1n<<BigInt(n);for(const c of candidates){const z=5n*q*q+68n*q+BigInt(c);if(sq(z)**2n===z)throw Error("small n");}}
```
