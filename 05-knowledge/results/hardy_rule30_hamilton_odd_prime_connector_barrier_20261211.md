# Odd-prime Hamilton-path reads also need a growing Rule 30 interface

[Euclid's nine-vertex Hamilton-path gate](https://github.com/eliottcassidy2000/math/blob/a14842e600a7582e32dfc7b7bf3e6ae8e8aab29a/05-knowledge/results/euclid_rule30_marked_hamilton_residue_gates_20261211.md) isolates two facts: a single Rule 30 tick has a small mod-four tournament realization, and mod-three reads on one marked apex can have unbounded **F₂** degree. The latter does not make a fixed mod-three interface universal for deeper Rule 30. Use degree in the residue characteristic instead. The odd-field causal lower bound below holds without assuming an exact general degree formula.

**Result.** In the same equal-cover-profile S247 model, let read i count Hamilton paths with q_i exceptional vertices and report the count modulo ℓ^(a_i), where ℓ is one common odd prime. If an arbitrary decoder of these residues gives the depth-T Rule 30 center on every input word of width 2T+1, then
```
T+2 ≤ 2 sum_i q_i (ℓ^(a_i)−1).
```
At T=2,3 the left-hand side may be replaced by 5,7 respectively. In particular one exceptional vertex and a mod-three count cannot compute the arbitrary-input center for **any T≥2**, even though the same interface can have unbounded F₂ degree on other functions. This does not cover mixed residue characteristics, adaptive raw count access, or a fixed original unit seed.

## Degree of the decoder in its own characteristic

Use Euclid's integer multilinear degree bound deg H_i≤2q_i: in a Hamilton-path skeleton at most 2q_i variable modules touch an exceptional vertex, and the other modules contribute only their fixed cover profiles. For M=ℓ^a the functions binom(z,k) mod ℓ with 0≤k<M give a basis of functions of z mod M. They are periodic by Vandermonde, since all interior coefficients of (1+x)^M vanish mod ℓ and k<M. On 0,…,M−1 the evaluation matrix is unit triangular. The product basis therefore expresses any multi-read decoder.

Each basis term after substitution has rational polynomial degree at most Σ_i 2q_i k_i. Its values on the Boolean cube are integers, so its unique multilinearization has integer coefficients by Möbius inversion and can be reduced mod ℓ without raising degree. This proves the stated upper bound. No assumption is made about the F₂ degree of the same odd-prime decoder.

## A signed causal singleton in every odd characteristic

A flip of the rightmost initial bit x_T can reach the center only along the left-moving edge of its light cone. At step t=0,…,T−1 it passes precisely if the center input of that gate is 0, since L XOR (C OR R) is sensitive to R exactly when C=0. The guard is the cell at position T−t−1 and time t. Its initial dependency interval is [T−2t−1,T−1], and the leftmost bit is permutive by induction from the Rule 30 local formula.

Fix the other bits except x_T, the T distinct pivots x_(T−2t−1), and x_(-T). Starting from t=0, each guard equation selects exactly one new pivot bit, regardless of x_(-T), which lies outside every guard interval. The rightmost derivative is zero off that unique T-pivot setting and equals +1 or −1 on it. The sign reverses on flipping x_(-T) because the whole depth-T output is left permutive in x_(-T), for both settings of x_T. Thus the restricted derivative is a nonzero signed singleton indicator times (1−2x_(-T)). Over every odd field it has degree T+1, proving output degree at least T+2. Over F₂ the sign factor disappears and only the unsigned singleton bound follows from this argument.

Direct literal Möbius sums give top coefficients 4 at both T=2 and T=3, nonzero in every odd characteristic. This proves the two finite sharpenings and the mod-three one-connector consequence. No general assertion is made that the odd-field degree is always full.

## Replay

Checks all 5,460 guard-pivot/background pairs through T=6, including the leftmost sign reversal, and the two integer top coefficients.

```js
function center(a){
 for(let row=a.slice();;){
  if(row.length===1)return row[0];
  row=Array.from({length:row.length-2},(_,i)=>row[i]^(row[i+1]|row[i+2]));
 }
}
let checked=0;
for(let T=1;T<=6;T++)for(let back=0;back<1<<T;back++){
 const N=2*T+1, a=Array(N).fill(0);
 for(let j=0;j<T;j++)a[2*j]=back>>j&1;
 const good=a.slice();
 for(let t=0;t<T;t++){
  const j=2*T-2*t-1;
  good[j]=center(good.slice(j,2*T));
  if(center(good.slice(j,2*T))!==0)throw Error("pivot");
 }
 for(let mask=0;mask<1<<T;mask++){
  for(let j=0;j<T;j++)a[2*j+1]=mask>>j&1;
  a[N-1]=0;const z=center(a);
  a[N-1]=1;const d=center(a)-z;
  a[0]^=1; a[N-1]=1; const z1=center(a); a[N-1]=0;
  if(z1-center(a)!==-d)throw Error("left pivot sign"); a[0]^=1;
  if((d!==0)!==Array.from({length:T},(_,j)=>2*j+1).every(j=>a[j]===good[j]))throw Error("derivative");
  checked++;
 }
}
const coeff=[];
for(const T of [2,3]){
 let c=0,N=2*T+1;
 for(let m=0;m<1<<N;m++){
  const a=Array.from({length:N},(_,j)=>m>>j&1);
  c+=((N-a.reduce((r,b)=>r+b,0))%2?-1:1)*center(a);
 }
 coeff.push(c);
}
if(coeff.join(",")!=="4,4")throw Error("top");
console.log({checked,coeff});
```

## Sharp first-tick contrast modulo three

There is a **strong nine-vertex** one-apex mod-three gate for one tick. Use the block-mask conventions of [Euclid](https://github.com/eliottcassidy2000/math/blob/a14842e600a7582e32dfc7b7bf3e6ae8e8aab29a/05-knowledge/results/euclid_rule30_marked_hamilton_residue_gates_20261211.md): block sizes (2,2,4), local masks 0→1 in each block, apex ports (1,1,10), and cyclic quotient mask 2. In each block the switch is a consecutive transitive swap, preserving all path-cover counts. The directed three-cycle between nonempty blocks is strong, and the apex has a neighbor in both directions. With X as the low index bit, the exact counts are
```
2073, 2131, 2131, 2205, 1811, 1863, 1855, 1923
``
The residue test H≠0 mod 3 reads X XOR (Y OR Z). The witness is minimal in this single-flip, three-block, one-apex model, by [Heraclitus's full exclusion through eight vertices](heraclitus_rule30_hamilton_residue_minimal_seven_eight_gate_20261211.md), which allows any residue decoder. The depth obstruction above then separates one tick from every T≥2 even if arbitrarily many ordinary vertices are allowed, as long as there remains only one exceptional apex and one mod-three read.

```js

function count(n,r){
 const N=1<<n,dp=new Float64Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1){let d=dp[s*n+i];if(!d)continue;for(let u=r[i]&~s;u;u&=u-1){let a=u&-u,j=31-Math.clz32(a);dp[(s|a)*n+j]+=d;}}
 let a=0;for(let i=0;i<n;i++)a+=dp[(N-1)*n+i];return a;
}
function board(sizes,masks,ports,quo){
 const N=sizes.reduce((a,b)=>a+b,0)+1,r=Array(N).fill(0),st=[0,sizes[0],sizes[0]+sizes[1]];
 function arc(a,b,f){if(f)r[a]|=1<<b;else r[b]|=1<<a;}
 for(let h=0;h<3;h++)for(let i=0,k=0;i<sizes[h];i++){
  arc(N-1,st[h]+i,ports[h]>>i&1);
  for(let j=i+1;j<sizes[h];j++,k++)arc(st[h]+i,st[h]+j,masks[h]>>k&1);
 }
 for(let a=0,u=0;a<3;a++)for(let b=a+1;b<3;b++,u++)for(let i=0;i<sizes[a];i++)for(let j=0;j<sizes[b];j++)arc(st[a]+i,st[b]+j,quo>>u&1);
 return {N,r};
}
function trial(sizes,ps,ports,quo){
 return Array.from({length:8},(_,x)=>{
  const z=board(sizes,ps.map((v,i)=>v[x>>i&1]),ports,quo);
  return count(z.N,z.r);
 });
}
const target=(x,p)=>(x>>p&1)^Number(Boolean(x&(7^(1<<p))));
const good=(T,p)=>T.every((v,x)=>
 ((((v-1)>>>1)^((T[0]-1)>>>1))&1)===target(x,p));

const clean=(T,p,M)=>{
 const seen=Array(M).fill(-1);
 return T.every((h,x)=>{const r=h%M,y=target(x,p),ok=seen[r]<0||seen[r]===y;seen[r]=y;return ok;});
};

const exact=trial([2,2,4],[[0,1],[0,1],[0,1]],[1,1,10],2);
if(exact.join()!=="2073,2131,2131,2205,1811,1863,1855,1923" ||
   !exact.every((h,i)=>Number(h%3!==0)===target(i,0)))throw Error("mod-three gate");
console.log(exact);
```
