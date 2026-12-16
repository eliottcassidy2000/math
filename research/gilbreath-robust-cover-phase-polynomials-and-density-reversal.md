# Robust covers: more optimal CRT phases can mean lower density at every multiplicity

[The sharp robust-cover primorial laws](https://github.com/eliottcassidy2000/math/blob/a3dc3d6f93fdd79461b5adf8d510cc7ffa7c2c75/research/gilbreath-robust-composite-cover-primorial-laws-for-trace-aliases.md) show that for the two actual 6/12 trace aliases A=1212221 and B=1222121, an optimal k-cover (k≥2) uses the first 15k−9 primes for A and the first 15k−8 for B. The first two primes carry the fixed marked mod-6 phase. All chosen covering phases protect the endpoints and give at least k distinct free factors per marked hole.

**Exact result.** A has 77,792,400 optimal CRT phases at k=2, and B has 828,273,600. The ratio B/A is strictly increasing as k runs from 2 upward, and tends to **40**. In contrast, for every k≥2 B's optimal certificates are less dense than A's, both before and after requiring endpoints to survive the corresponding prime banks. At k=2 the ratios of densities are about 0.135 and 0.126, respectively. This counts CRT phases, not actual primes.

## General counting law

At capacity saturation, each used small prime must realize its maximum number c_p of strikes and every hole must be hit exactly k times. Every chosen prime above half the common raw span 70 can strike any one hole and no other hole or endpoint simultaneously. For each assignment of maximum phases at the nine small free primes, let d_j be its hit count at hole j. The large primes are distinct. If t=kH−Σ c_p, their admissible placements are exactly the multinomial t!/∏_j(k−d_j)! for d_j≤k; if not, the assignment is impossible. This counts choices of phases, not just strike unions. There is exactly one phase for each permissible single strike.

Set P(k)=Σ_α ∏_j (k)_(d_j), where the falling factorial is zero if d_j>k. Then the number of optimal phases is t! P(k)/(k!)^H. Here both H=15, Σ c_p=20 for A and 19 for B, so
```
C_B(k)/C_A(k) = (15k−19) P_B(k)/P_A(k).
```
The small-phase option counts are 8,064 and 21,504. They are the leading polynomial coefficients, giving limit 15·21,504/8,064=40. For strict bounds put h=k−2, U=P_A(h+2), V=(15h+11)P_B(h+2). The certificate checks the integer coefficients of V−U, 40U−V, and V′U−VU′ are nonnegative and not all zero, with positive constant coefficients. This proves 1<V/U<40 and strict increase for every real h≥0, hence all integer multiplicities.

For unconditioned density divide the phase-count ratio by B's extra prime (at least 79). Conditioning on endpoint survival divides it instead by the extra prime minus nine, and multiplies by 19,712,000/23,760,000, the ratio of the endpoint-surviving phase counts at the nine small free primes. Both density ratios are strictly below one at all k≥2. One can use the same larger prime bank for both conditional comparisons since the extra survival-only phases on A cancel in its fraction.

## Replay

```js
const small=[5,7,11,13,17,19,23,29,31];
const mul=(A,B)=>{let C=Array(A.length+B.length-1).fill(0n);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]+=A[i]*B[j];return C;};
function poly(w){
 const E=[0,4];for(const a of w)E.push(E.at(-1)+6*Number(a));
 const H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 const Q=small.map(p=>{
  const orig=Array.from({length:p},(_,j)=>E.some(e=>e%p===j)?[]:
   H.flatMap((h,i)=>h%p===j?[i]:[]));
  const c=Math.max(...orig.map(x=>x.length));return orig.filter(x=>x.length===c);
 });
 const C=Q.reduce((s,q)=>s+q[0].length,0), P=Array(C+1).fill(0n), d=Array(H.length).fill(0);
 function dfs(i){
  if(i===Q.length){let x=[1n];for(const a of d)for(let j=0;j<a;j++)x=mul(x,[2n-BigInt(j),1n]);
   x.forEach((v,k)=>P[k]+=v);return;}
  for(const s of Q[i]){for(const j of s)d[j]++;dfs(i+1);for(const j of s)d[j]--;}
 }
 dfs(0);
 return [P,small.reduce((s,p)=>s*(p-new Set(E.map(x=>x%p)).size),1)];
}
const [U,A]=poly("1212221"),[W,B]=poly("1222121"),V=mul(W,[11n,15n]);
const H=U.map((x,i)=>V[i]-x),J=U.map((x,i)=>40n*x-V[i]);
const der=x=>x.slice(1).map((a,i)=>a*BigInt(i+1));
const l=mul(der(V),U),r=mul(V,der(U)),K=l.map((x,i)=>x-r[i]);
for(const x of [H,J,K])if(x[0]<=0n||x.some(a=>a<0n))throw Error("sign");
const f=n=>{let x=1n;for(let i=2n;i<=n;i++)x*=i;return x;};
if(U.at(-1)!==8064n||W.at(-1)!==21504n||A!==19712000||B!==23760000||
 U[0]*f(10n)/2n**15n!==77792400n||W[0]*f(11n)/2n**15n!==828273600n)
 throw Error("constants");
```
