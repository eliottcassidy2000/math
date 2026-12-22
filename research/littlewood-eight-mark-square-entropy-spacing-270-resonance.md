# Eight-mark squares: exact entropy at every spacing and the spacing-270 transition

Dec 22, 2026. Builds on the independently demonstrated spacing reopening at eight marks, the carry-freezing by finite differences, and the five-mark entropy transfer. Let M=1+10^h+...+10^(7h). The set of real numbers x for which x and M²x both eventually use only decimal digits 6 and 7 has Hausdorff dimension H_h/log 10. This note computes H_h for **every h** using a small exact weighted cycle problem. The assertion is about that simultaneous restriction, not pi.

## 1. Carry lanes and entropy

At a common sufficiently late cutoff write U_i=.u_i u_(i+1)..., V_i=.v_i v_(i+1)... in binary *decimal* digits after removing 2/3. For Q=1+S^h+...+S^(7h), Z_i=Q²U_i−V_i is integer because M²=1 mod3. It is bounded, with 0<=Z_i<=7 (a possible negative value is greater than -1). The identity
```
(1-S^h)^2 Z = (1-S^(8h))^2 U - (1-S^h)^2 V
```
bounds the integer left side in absolute value by 4/9. Thus Z is affine along each h-lane and boundedness forces it constant there. Write c,d for this lane's and the next physical lane's carries, respectively. The width15 triangular weighted window (1,2,...,8,...,2,1) along this lane must lie in the two-level band {10c-d,10c-d+1}, with c,d in 0..7. Conversely any set of such lane tapes, interleaved according to a cyclic carry word, realizes the actual decimal multiplication identity by telescoping.

Let lambda_W be spectral radius of the width14 binary shift graph whose appended bit is accepted when the width15 weighted sum lies in {W,W+1}, and lambda_W=0 if no recurrent SCC. For W<0 only W=-1 could occur; its weight0-only tape exists. In the carry transition c=0,d=1, thus W=-1 has lambda=1, exactly as in the direct table. For W>63 only W=64 has the constant all-one tape (lambda=1), but this does not arise for allowable c,d since 10*7-6=64 can arise, so include it. More negative/positive W impossible. Complementation gives lambda_W=lambda_(63-W). In particular lambda_(-1)=lambda_64=1.

For a fixed cyclic carry word c_0,...,c_(h-1) the h lane shifts are independent, so the entropy per physical digit is (1/h)sum log lambda_(10c_i-c_(i+1)). In each finite subshift the entropy is the log of the largest SCC spectral radius, by counting labeled paths (initial register finite, appended bit determines next register). Hausdorff dimension follows from the same count and the Perron measure on the maximizing SCC; the base-ten cylinders have separation proportional to their size, and products of the h measures give the lower bound after interleaving. The finite union over phases, followed by the countable union of finite prefixes for eventual restriction, keeps the maximum. Thus h is the exact length of a closed walk on eight carry vertices with additive edge weight log lambda.

## 2. Four named cycles, three deficit prices

Use the following cycle products (the cycles are specified in order and close back to their first vertex):
```
A = product on (1,3,6,4),   length 4
B = product on (2,5),       length 2
C = product on (2,4),       length 2
T = product on (1,2,4),     length 3.
```
Put alpha=(log A)/4, b=2alpha-log B, c=2alpha-log C. Numerically alpha=.1091943189, b=.00009833652, c=.01319338. The best two-cycle is disjoint from the best four-cycle. The other equally good C cycle is (3,5), which *does* share a vertex with A. The least-loss odd cycles of length5 are (2,5,3,6,4) and (1,3,5,2,4): their product is C sqrt(A B) exactly, by the reflection relation on lambda_W. Their deficit relative to 5alpha is c+b/2.

The maximum H_h is:
```
h=1:               0
h=3:               log(T)/3
h=0 mod4:          alpha
h=2 mod4:          alpha - min(h*b/2,c)/h
h=1 mod4, h>=5:    alpha - (c+b/2)/h
h=3 mod4, h>=7:    alpha - (c+3*b/2)/h.
```
In the h=2 mod4 class the switch from repeating the two-cycle to combining the four-cycle with one C seam is **exactly at h=270** (h<=266 uses the two-cycle). The global optimum is attained only at multiples of four, by repeating (1,3,6,4) up to cyclic start. Approximate dimension there is .047422 (alpha/log10). Notably spacing 2 is only .00004917 in entropy per digit below the global optimum; the near tie is why a 270-position threshold occurs.

Proof via simple cycles: every closed walk decomposes into simple cycles. The exact finite certificate below shows b>0,c>b, that aside from A,B,C and the two five-cycles just named and the reflected C cycle, every simple cycle has deficit strictly greater than c+3b/2. Therefore A is the unique maximum mean. In residue class 2 mod4, a walk using only A and B cannot mix them (disjoint vertices), so it repeats B; any other walk costs at least c, attained by joining C to repeated A for h>=6. At h=2 the B choice is better. Odd h must either contain an odd special five-cycle or an expensive cycle. For 1 mod4, one special five with A repetitions is optimal. For 3 mod4 and h>=7, it needs one B in addition to the five-cycle and A's. Both are connected to the five-cycle; any alternative cheap composition costs at least as much (C costs more than B and three five-cycles are already too expensive). For h=3 enumeration gives the T cycle or its complement, larger product than a two-cycle plus loop. The isolated loop cases h=1 are all radius1. This proves the formula for every h rather than checking a finite range of spacings.

## 3. Exact spectral/cycle certificate

The following rational bounds on lambda_W, scaled by 10^9, are obtained by Collatz-Wielandt on each genuine SCC via positive integer vectors from (I+A)^t 1. Here rows list W: lower, upper. The two endpoint bands -1 and 64 have radius 1, as noted above. Remaining W use symmetry and unlisted values have no recurrent cycle.
```
0  1000000000 1000000000
7  1085070244 1085070247
8  1064309706 1064309709
9  1000000000 1000000000
14 1000000000 1000000000
15 1115324227 1115324230
16 1115060166 1115060171
17 1064193026 1064193031
18 1000000000 1000000000
21 1000000000 1000000000
22 1078213586 1078213590
23 1146162710 1146162714
24 1146534493 1146534497
25 1101074908 1101074913
26 1041015869 1041015874
27 1000000000 1000000000
28 1000000000 1000000000
29 1042785707 1042785711
30 1107229439 1107229444
31 1157074751 1157074756
```

Here is a self-contained integer replay to regenerate them, including Tarjan SCC decomposition and the simple-cycle comparisons. Note the constant bands -1,64 add seam edges 0->1 and 7->6. Including these gives the complete graph (not just interior bands).
```js
function bound(W){
 let N=1<<14,w=Array.from({length:15},(_,j)=>Math.min(j+1,15-j)),adj=new Map();
 for(let i=0;i<N;i++){
  let s=0;for(let j=0;j<14;j++)s+=w[j]*(i>>(13-j)&1);
  for(let b=0;b<2;b++)if(s+b===W||s+b===W+1){
   let j=(2*i+b)%N;if(!adj.has(i))adj.set(i,[]);adj.get(i).push(j);if(!adj.has(j))adj.set(j,[]);
  }
 }
 let ids=new Map(),low=new Map(),stack=[],on=new Set(),comps=[],time=0;
 function dfs(i){
  ids.set(i,time);low.set(i,time++);stack.push(i);on.add(i);
  for(let j of adj.get(i))if(!ids.has(j)){dfs(j);low.set(i,Math.min(low.get(i),low.get(j)))}else if(on.has(j))low.set(i,Math.min(low.get(i),ids.get(j)));
  if(ids.get(i)===low.get(i)){let a=[],j;do{j=stack.pop();on.delete(j);a.push(j)}while(j!==i);comps.push(a)}
 }
 for(let i of adj.keys())if(!ids.has(i))dfs(i);
 let S=1000000000n,L=0n,H=0n;
 for(let a of comps){
  let map=new Map(a.map((x,i)=>[x,i])),ar=a.map(x=>adj.get(x).filter(j=>map.has(j)).map(j=>map.get(j)));
  if(a.length===1&&!ar[0].length)continue;
  let lo,hi;
  if(ar.every(r=>r.length===1)){lo=hi=S}
  else{
   let v=ar.map(()=>1n);
   for(let t=0;t<4000;t++){
    let u=v.map((x,k)=>x+ar[k].reduce((s,j)=>s+v[j],0n));
    if(t%20===19||t===3999){
     lo=10n*S;hi=0n;
     for(let k=0;k<v.length;k++){let q=(u[k]-v[k])*S,p=v[k],l=q/p,h=(q+p-1n)/p;if(l<lo)lo=l;if(h>hi)hi=h}
     if(hi-lo<=5n)break;
    }v=u;
   }
  }
  if(lo>L)L=lo;if(hi>H)H=hi;
 }
 return [L,H];
}
let Z=Array.from({length:32},(_,W)=>bound(W)),S=1000000000n;
function f(c,d){let W=10*c-d;if(W===-1||W===64)return [S,S];if(W<0||W>63)return [0n,0n];return Z[Math.min(W,63-W)]}
function prod(p){return [0,1].map(t=>p.reduce((s,c,i)=>s*f(c,p[(i+1)%p.length])[t],1n))}
let A=prod([1,3,6,4]),B=prod([2,5]),C=prod([2,4]),T=prod([1,2,4]);
let special=new Set(["1,3,6,4","2,5","2,4","3,5","2,5,3,6,4","1,3,5,2,4"]);
let count=0;
function go(p){
 let s=p[0],u=p.at(-1);
 if(f(u,s)[0]){
  count++;let [l,H]=prod(p);
  if(!special.has(p.join())&& A[0]**BigInt(p.length)*C[0]**4n*B[0]**6n<=H**4n*A[1]**5n)throw Error("expensive-cycle bound "+p);
  if(p.length===3&&p.join()!=="1,2,4"&&p.join()!=="3,6,5"&&H>=T[0])throw Error("three-cycle");
 }
 for(let d=s+1;d<8;d++)if(!p.includes(d)&&f(u,d)[0])go([...p,d]);
}
for(let s=0;s<8;s++)go([s]);
if(A[0]<=B[1]**2n||B[0]<=C[1]||T[0]<=B[1]*S)throw Error("ordering");
if(!(A[1]**264n*C[1]**4n < B[0]**532n))throw Error("266");
if(!(A[0]**268n*C[0]**4n > B[1]**540n))throw Error("270");
console.log("certified cycles",count);
```
Each expensive-cycle comparison is the exponentiated deficit inequality, with denominator 10^9 factors canceling. The final two inequalities compare the price 133b or 135b to c without logarithmic rounding. The spectral interval certificates apply to the actual (nonnegative) graph, including periodic irreducible SCCs by adding identity before the Collatz-Wielandt iteration.

## Older archive links

- [Ranks are tensions, strategy cube THM-4482](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4482-ranks-are-tensions-strategy-cube.md): optimal potential/maximum cycle mean as a structural certificate.
- [Marked circuit component gain and one-seam alphabet](https://github.com/eliottcassidy2000/math/blob/main/research/weil-marked-circuit-component-gain-and-one-seam-alphabet.md): retain the named seam, not a scalar entropy maximum. Here the top 2-cycle and 4-cycle cannot be concatenated because their vertices are disjoint.
- [Nondyadic unique-cycle inverse cap gap](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-gilbreath-nondyadic-unique-cycle-inverse-cap-gap.md): exact cycle deficit pricing, now for the carry-phase entropy rather than a prime wheel.

The square multiplier family therefore has fully quantified arithmetic language entropy. None of this proves that pi belongs to, or is excluded from, the particular decimal languages.
