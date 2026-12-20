# Rule 172: exact finite-seed clock with weight and ties

The [lattice extreme law](https://github.com/eliottcassidy2000/math/blob/40e92f5cd1af04a6b282fc8f08004cd9f6b049c0/research/fermat-rule172-random-chamber-lattice-extreme-law.md) and [marked extreme law](https://github.com/eliottcassidy2000/math/blob/13f26040a484d370075dee02b5dcc072bcdede7e/research/gauss-rule172-marked-extreme-chamber-law.md) have an exact finite counterpart. No iid approximation or independent chamber count is required. It works even when the sample is uniform among seeds with exactly k ones.

Let x mark length, a mark each 1, v mark each chamber whose settling tick is exactly t. Write W₁=1,W₂=a, W_k=a W_(k−1)+a W_(k−2), counting chamber words of width k without their initial-a weight. The recurrence reads either an initial 1 adjacent to the next 1 or an initial 1 followed by 01; all zeros have weight 1. A chamber starts and ends in 1, has no internal 00, and takes width minus one ticks plus one iff its penultimate bit is 0. Thus its deadline polynomial is
```
C_−1(x,a)=0,  C₀(x,a)=a x,
C_t(x,a)=a Σ_(1≤k≤t) W_k x^k + a² W_t x^(t+1)       (t≥1).
D_t=C_(t−1) + v(C_t−C_(t−1)).
```
The terminal term for t≥1 uses width t+1 and an ending 11. Let
```
Z=1/(1−x),   B=x²/(1−x).
F_t(x,a,v)=Z + Z² D_t/(1−B D_t).
```
Then [xⁿ aᵏ vʲ]F_t is exactly the number of n-bit seeds of weight k with settling tick at most t and with j chambers tying at that deadline. For j≥1 it is the exact joint law at true tick t for that number of last chambers. For j=0 it counts clocks strictly earlier, except that the all-zero seed contributes at t=0 as well. Divide by binom(n,k) for the fixed-weight probability, or sum with the Bernoulli weights a^k replaced by p^k(1−p)^(n−k). For n=4,k=2, two seeds already settle at tick 0, three attain tick 1, and one first settles at tick 3.

**Why the series is exact.** Each finite tape is either all zero (Z) or its decomposition consists of arbitrary initial zeros, a nonempty sequence of chamber words separated by runs of at least two zeros, and arbitrary final zeros. This parsing is unique. The padded boundary supplies missing exterior zeros at zero positional cost: there is no need to take a random unfinished chamber as if it were an iid complete one. The deterministic chamber law from the pinned work ensures the global timer is the maximum of the components; the power of v counts precisely the chambers tied at the named deadline. To retain the bonus mark as well, replace v(C_t−C_(t−1)) by v[(C_t−C_(t−1)−J_t)+wJ_t] where J_t counts exact-t chambers ending in 01. For t≥3, J_t=a² W_(t−2) x^t; for t<3, J_t=0. Indeed a bonus chamber at tick t has width t and its final 01 extends a width-(t−2) chamber. The ending mark and weight may therefore be conditioned jointly.

**Exact replay.** The code below calculates the two sides independently: direct Rule 172 updates on the zero-padded seed, and the coefficient recurrence of F_t by last-1 position and chamber concatenation. It compared 16,383 seeds and 1,692 nonzero coefficient records through length 13, including t=0 and padded final chambers.

```javascript
function timer(a){let t=0;while(true){const b=a.map((x,i)=>a[i-1]?(a[i+1]||0):x);if(b.every((x,i)=>a[i]===x))return t;t++;a=b;}}
const H=(a)=>{let chambers=[];for(let i=0;i<a.length;){if(!a[i]){i++;continue;}let j=i;while(j+1<a.length&&(a[j+1]||a[j+2]))j++;if(!a[j])throw Error("end");chambers.push(j-i+(j>i&&!a[j-1]?1:0));i=j+1;}return chambers;};
const key=(n,r,t,j)=>[n,r,t,j].join();const actual=new Map();let checks=0,N=13;
for(let n=0;n<=N;n++)for(let m=0;m<(1<<n);m++){
 const a=Array.from({length:n},(_,i)=>m>>>i&1),r=a.reduce((s,x)=>s+x,0),t=timer(a),h=H(a),M=Math.max(0,...h);
 if(t!==M)throw Error([a,t,M]);
 for(let d=t;d<=N;d++){const k=key(n,r,d,h.filter(x=>x===d).length);actual.set(k,(actual.get(k)||0)+1);}checks++;
}
function counts(N,t){
 const pool=Array.from({length:N+1},()=>new Map());
 // C_t: Mark each accepted chamber whose time equals t.
 for(let w=1;w<=N;w++)for(let m=0;m<(1<<Math.max(0,w-2));m++){
  const a=w===1?[1]:[1,...Array.from({length:w-2},(_,i)=>m>>>i&1),1];
  if(a.some((x,i)=>i&&x===0&&a[i-1]===0))continue;
  const v=w-1+(w>1&&a[w-2]===0?1:0);
  if(v>t)continue;const r=a.reduce((s,x)=>s+x,0),j=+(v===t),k=r+","+j;
  pool[w].set(k,(pool[w].get(k)||0)+1);
 }
 const last=Array.from({length:N+1},()=>new Map()), out=new Map();
 // States finish exactly at the last 1. Prefix zeros are unrestricted;
 // each between-chamber gap starts with 00 and contains only zeros.
 for(let n=0;n<=N;n++){
  for(let w=1;w<=n;w++)for(const [k,count] of pool[w]){
   const [r,j]=k.split(",").map(Number);
   const add=(a,b,c)=>{const s=a+","+b;last[n].set(s,(last[n].get(s)||0)+c);};
   add(r,j,count);
   for(let end=1;end<=n-w-2;end++)for(const [s,d] of last[end]){
     const [rr,jj]=s.split(",").map(Number);add(r+rr,j+jj,count*d);
   }
  }
  out.set(key(n,0,t,0),1);
  for(let end=1;end<=n;end++)for(const [s,d] of last[end]){
   const [r,j]=s.split(",").map(Number);const k=key(n,r,t,j);out.set(k,(out.get(k)||0)+d);
  }
 }
 return out;
}
let coeff=0;for(let t=0;t<=N;t++){const p=counts(N,t);for(const [k,v] of p){if(actual.get(k)!==v)throw Error([k,v,actual.get(k)]);coeff++;}for(const [k,v] of actual)if(Number(k.split(",")[2])===t&&p.get(k)!==v)throw Error(k);}
if(checks!==16383||coeff!==1692)throw Error('replay count');

```

This adds a finite-size, fixed-weight distribution to the Rule 172 control. It neither transfers permanent separators to Gilbreath nor solves any Rule 30 prize.
