# Random erasures distinguish the two fixed-start guard Pareto choices

Compare the two [exact period/cutoff objectives](https://github.com/eliottcassidy2000/math/blob/f304de9f7c9def888cc4cb07d2cdc9815cf68cc1/research/weil-gilbreath-two-erasure-one-waiver-minimum-period.md) on six actual consecutive-prime windows. Both selections tolerate any two erased prime reports while leaving at most one unresolved site. But in all three windows where the objective changes the chosen bank, the minimum-cutoff bank (more reporters, larger product) has **strictly smaller chance of at least two unresolved sites** at every common erasure count from 3 up to the range in the table. For an erasure set of size three chosen uniformly from the relevant bank, at 4,771,759,919 the break rates are **118/6545** for the minimum-period choice and **54/14190** for the minimum-cutoff choice. These are conditional experiments on fixed banks, not probabilities of primality or random CRT phases.

| Actual start | Minimum-period size | Minimum-cutoff size | Erasure counts where the minimum-cutoff choice is strictly safer |
|---:|---:|---:|---|
| 456792191 | 35 | 35 | same bank |
| 4771759919 | 35 | 45 | 3–35 |
| 591027781433 | 42 | 42 | same bank |
| 1311466727 | 31 | 42 | 3–31 |
| 5658477233 | 25 | 30 | 3–22; ties thereafter |
| 4034348767 | 25 | 25 | same bank |

## Sparse exact law

Split the *chosen* report bank into shared primes (used at multiple skipped sites) and private ones. Condition on the exact subset of shared primes erased. For a hole with k private reporters, its factor is (1+x)^k unless all its shared primes were erased. In that case the factor is (1+x)^k+(y−1)x^k, since erasing all k private primes also loses that hole. Multiply the factors across holes, weighting each shared subset by x to its size, then sum. The coefficient of x^r y^j gives the number of ways to erase r reports and lose j holes. No private reporter is assigned twice. Truncating to y-degree one gives the two needed counts, with tail recovered by subtracting from binom(bank size,r). This is the [fixed-window shared-prime law](https://github.com/eliottcassidy2000/math/blob/3848e779aa2b324808df774bb2dab6b3b27d36da/research/lagrange-gilbreath-fixed-window-exact-erasure-laws-and-cutoffs.md) applied to *optimized* banks and compared at every common erasure count. The [atlas named-pair budget](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) and [matched-cut distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explain why conditional products must keep the same shared-erasure set. The higher robustness at random fixed erasure count does not establish stochastic optimality among all feasible banks.

## Exact replay

The embedded selected banks are the unique minimum-product choices at the two stated cutoffs, as computed in the linked optimization. Trial division verifies the holes and marks; the coefficient replay is checked against independent literal erasures through size five.

```js
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,H,Q};
}
const data=A.map(x=>frontier(...x)), banks=[{"P":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,67,71,89,193,331,383,389,439,587,1129,1481,2659,10663,42839,1174273,5132497,14735233,152264083,152264089,152264093]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,67,71,89,193,331,383,389,439,587,1129,1481,2659,10663,42839,1174273,5132497,14735233,152264083,152264089,152264093]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,37,41,43,59,61,71,89,103,127,163,179,193,239,337,587,607,1103,1787,2687,11717,39409,251145259,433796357,681679997,954351991,1590586663]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,37,41,43,47,59,61,71,89,103,127,163,179,193,239,337,587,607,761,1019,1103,1787,1879,2687,5501,11717,39409,40361,829727,1775869,8885959,15442589,227226667,251145259,433796357,681679997,954351991]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,67,71,73,83,103,113,127,197,271,509,677,829,1201,4229,5521,8111,11027,34319,35069,198469,334177,1768607,17221591,20380268327,65669753497,84432540211,84432540217]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,67,71,73,83,103,113,127,197,271,509,677,829,1201,4229,5521,8111,11027,34319,35069,198469,334177,1768607,17221591,20380268327,65669753497,84432540211,84432540217]}},{"P":{"curr":[3,5,7,11,13,17,19,29,31,37,41,47,59,61,67,109,113,131,223,229,269,421,1201,1231,2693,3407,4093,320417,486991,52458671,145718527]},"Pc":{"curr":[3,5,7,11,13,17,19,29,31,37,41,43,47,59,61,67,71,83,109,113,131,173,223,229,269,277,421,1097,1109,1201,1231,2693,3407,4093,128311,320417,486991,4875341,5024777,33627353,52458671,62450797]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,41,67,97,199,239,419,787,887,1987,2707,17839,317197,2847749,7189933,808353899,1131695447]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,41,67,97,107,179,199,239,419,787,887,1987,2707,5927,17839,317197,2847749,7189933,39023981,138011641,808353899]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,41,47,53,577,5297,6011,25759,53629,75227,156619,671161,82333649,212334149,448260979,806869757,1344782927]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,41,47,53,577,5297,6011,25759,53629,75227,156619,671161,82333649,212334149,448260979,806869757,1344782927]}}];
const R=(()=>{

const C=Array.from({length:80},(_,n)=>{let a=[1n];for(let j=1;j<=n;j++)a.push(a[j-1]*BigInt(n-j+1)/BigInt(j));return a;});
function lossLaw(Q,B){
 const count=new Map(B.map(p=>[p,Q.filter(L=>L.includes(p)).length]));
 const shared=B.filter(p=>count.get(p)>1),S=new Map(shared.map((p,i)=>[p,1<<i]));
 const H=Q.map(L=>{let m=0,k=0;for(const p of L)if(count.has(p)){if(S.has(p))m|=S.get(p);else k++;}return {m,k};});
 const n=B.length,U=Array(n+1).fill(0n),V=U.slice();
 for(let m=0;m<2**shared.length;m++){
  let e=0;for(let x=m;x;x&=x-1)e++;
  let A=[1n],D=[0n];
  for(const {m:z,k} of H){
   const can=(z&~m)===0,X=Array(A.length+k).fill(0n),Y=X.slice();
   for(let i=0;i<A.length;i++)for(let j=0;j<=k;j++){
    if(can&&j===k)Y[i+j]+=A[i];else{X[i+j]+=A[i]*C[k][j];Y[i+j]+=D[i]*C[k][j];}
   }
   A=X;D=Y;
  }
  for(let i=0;i<A.length;i++){U[i+e]+=A[i];V[i+e]+=D[i];}
 }
 return {n,U,V};
}
return data.map((q,i)=>{
 const bank=banks[i];const a=lossLaw(q.Q,bank.P.curr),b=lossLaw(q.Q,bank.Pc.curr);
 const sep=[[],[],[]];for(let r=0;r<=a.n;r++){
  const F=(C[a.n][r]-a.U[r]-a.V[r])*C[b.n][r]-(C[b.n][r]-b.U[r]-b.V[r])*C[a.n][r];
  sep[F<0n?0:F>0n?2:1].push(r);
 }
 return {n:q.n,sep,laws:[a,b].map(t=>({n:t.n,U:t.U.map(String),V:t.V.map(String)}))};
});
})();
const brute=[[[[533,62],[5174,1257],[35101,14174],[177651,106566]],[[533,62],[5174,1257],[35101,14174],[177651,106566]]],[[[532,63],[5142,1285],[34663,14440],[174148,107262]],[[927,63],[12466,1670],[120340,26369],[889161,286237]]],[[[786,75],[9437,1901],[80040,26977],[512219,256275]],[[786,75],[9437,1901],[80040,26977],[512219,256275]]],[[[407,58],[3377,990],[19400,9226],[82464,56985]],[[803,58],[10020,1405],[89610,20248],[612405,200689]]],[[[255,45],[1620,601],[6960,4281],[21589,19675]],[[390,45],[3254,751],[18977,7107],[82512,44896]]],[[[255,45],[1606,628],[6750,4618],[20150,21453]],[[255,45],[1606,628],[6750,4618],[20150,21453]]]];
for(let i=0;i<R.length;i++)for(let side=0;side<2;side++)for(let r=2;r<=5;r++){
 const t=R[i].laws[side];if(String([t.U[r],t.V[r]])!==String(brute[i][side][r-2]))throw Error("literal check");
}
if(JSON.stringify(R.map(x=>x.sep.map(y=>[y.length,y[0]??null,y.at(-1)??null])))!==
JSON.stringify([[[0,null,null],[36,0,35],[0,null,null]],[[0,null,null],[3,0,2],[33,3,35]],[[0,null,null],[43,0,42],[0,null,null]],[[0,null,null],[3,0,2],[29,3,31]],[[0,null,null],[6,0,25],[20,3,22]],[[0,null,null],[26,0,25],[0,null,null]]]))throw Error("comparison");
console.log(R);
```
