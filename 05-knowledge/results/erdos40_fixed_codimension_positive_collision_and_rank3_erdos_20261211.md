# Erdős #40: a positive collision expansion at every fixed binary codimension

**PROVED (binary CRT address model).** The best energy correction at every fixed codimension \(r\) has a sharp exponential rate, and all optimizing check-column inventories stay within bounded distance of the repeated projective simplex. A finite lexicographic calculation gives the exact eventual correction at \(r=3\) in all seven residue classes. This extends the [two-check mean/peak tradeoff](erdos40_two_parity_checks_exact_mean_peak_tradeoff_erdos_20261211.md); it does not settle general [Erdős #40](https://www.erdosproblems.com/40).


Concurrent result: [Heraclitus’s mean-versus-peak theorem](heraclitus_erdos40_fixed_check_rank_mean_peak_gap_20261211.md) independently obtains the fixed-rank exponent and column rigidity, and also classifies the optimal peak with a (2^{r-1}) gap. The additional results here are the exact positive conditional expansion, the eventual finite reduction, and the rank-three coefficients.

## 1. An exact expansion without signed cancellation

Let \(H\) be a full rank \(r\)-by-\(n\) binary check matrix with columns \(h_i\), \(V=\ker H\), and \(J\) the number of ordered disjoint-support pairs in \(V^2\). Put \(\Delta=4^rJ/3^n-1\). The normalized mean modular fibre size is
\[
 J/|V|=(3/2)^n\,2^{-r}(1+\Delta)
\]
in the [binary CRT model](erdos40_overlap_swap_energy_and_linear_address_codes_erdos_20261211.md) with distinct sums for the three local unordered pairs.

For \(\alpha\ne0\), put \(W_\alpha=\{i:\alpha\cdot h_i=1\}\), \(w_\alpha=|W_\alpha|\), \(s_\alpha=\sum_{i\in W_\alpha}h_i\). Let \(p_\alpha\) be the probability that independent Bernoulli-\(1/3\) variables on \(W_\alpha^c\) produce syndrome \(s_\alpha\). Then
\[
 \boxed{\ \Delta=\sum_{\alpha\ne0} 3^{-w_\alpha}
                   (1+2^r p_\alpha).\ } \tag{1}
\]
In particular an odd \(w_\alpha\) has \(p_\alpha=0\), since its target syndrome is outside the hyperplane containing all the remaining columns.

For the proof, draw independently at each coordinate a uniform pair from 00, 10, 01, labeling the two rows \(X,Y\). Then \(J/3^n=\Pr(HX=HY=0)\). Given \(X\), the remaining \(Y\) bits are independent fair bits on the zero coordinates of \(X\), and are zero elsewhere. The conditional probability of \(HY=0\) is \(2^{-r}\) times the number of dual vectors vanishing on the remaining columns. Thus
\[
 4^r\Pr(HX=HY=0)=2^r\Pr(HX=0)
       +2^r\sum_{\alpha\ne0}\Pr(HX=0,\ W_\alpha\subseteq\operatorname{supp}X).
\]
The first term is \(1+\sum_{\alpha\ne0}3^{-w_\alpha}\), by the one-syndrome Fourier sum. In the second, prescribing the \(W_\alpha\) bits costs \(3^{-w_\alpha}\); the rest must produce \(s_\alpha\). This proves (1). In particular negative rank-two Fourier terms cannot cancel the leading lower bound. If \(d=\min_{\alpha\ne0}w_\alpha\), then
\[
 3^{-d}\le\Delta\le(4^r-1)3^{-d}.
\]
For the upper bound one may either use (1) with a slightly larger constant, or the two-syndrome Fourier expansion: its \(4^r-1\) nonconstant terms each have absolute value \(3^{-|W_\alpha\cup W_\gamma|}\le3^{-d}\), with \(W_0=\varnothing\).

## 2. Sharp exponent, rigidity of near-optimal columns, and a finite exact reduction

Fix \(r\) and let \(v=2^r-1\), \(a=2^{r-1}\), \(\rho=a/v\). Every nonzero column is counted in exactly \(a\) of the dual weights. If there are \(z_0\) zero columns, then \(\sum_{\alpha\ne0}w_\alpha=a(n-z_0)\) and \(d\le\rho n\). Conversely, take \(\lfloor n/v\rfloor\) copies of every nonzero column and fill the leftover columns. This gives \(d\ge a\lfloor n/v\rfloor\) for large \(n\). Hence
\[
 \min_H\Delta=\Theta_r(3^{-\rho n}).
\]
For codimensions two and three the exponents are \(2/3\) and \(4/7\), respectively.

If \(\Delta\le K3^{-\rho n}\) with \(K\) fixed, (1) gives \(d\ge\rho n-\log_3 K\). Averaging therefore gives \(z_0=O_{r,K}(1)\), and every \(w_\alpha=\rho n+O_{r,K}(1)\), since the sum cannot exceed \(v\rho n\). For \(h\ne0\) the multiplicity \(m_h\) is recovered by inverse Walsh:
\[
 m_h=-2^{1-r}\sum_{\alpha\ne0}w_\alpha(-1)^{\alpha\cdot h}.
\]
Thus \(m_h=n/v+O_{r,K}(1)\) for every nonzero column type, not just for the average type.

For **exact** optimization at sufficiently large lengths, write \(n=vq+s\) and \(m_h=q+e_h\). The just-proved rigidity puts all optimal integer offsets \(e_h\) and zero counts in a finite range depending only on \(r\), with \(z_0=s-\sum e_h\). For each offset profile, split the two-syndrome Fourier sum into ordered dual pairs of rank 1 and 2. A rank-one union support has weight \(a q\) plus its offset. A rank-two union has weight \(3\cdot2^{r-2}q\) plus its offset. Thus at \(r\ge2\)
\[
 \Delta=3^{-a q}A(e)+3^{-3\cdot2^{r-2}q}B(e).
\]
The signs in both coefficients are unchanged by incrementing \(q\) when \(r\ge3\): each sign counts the columns taking two specified independent dual coordinates to 1 and picks up \(2^{r-2}\), which is even. At \(r=2\) one also fixes \(q\bmod2\). The signs of the rank-one part are periodic for the same reason (or directly from weight parity). For a fixed residue class, the coefficient pair of the eventual optimum is therefore obtained by a finite lexicographic minimum, first minimizing \(A\) and then \(B\). This reduction does not assert that the first few lengths in a residue class already have the eventual optimizer.

## 3. Exact eventual rank-three table

At \(r=3\), \(n=7q+s\), \(0\le s\le6\), the exact eventual optimum is \(\Delta=3^{-4q}A_s+3^{-6q}B_s\):
    
| \(s\) | \(A_s\) | \(B_s\) | labeled minimizing inventories |
|---:|---:|---:|---:|
| 0 | \(47/3\) | \(14/3\) | 147 |
| 1 | \(31/3\) | \(-38/9\) | 196 |
| 2 | \(5\) | \(10/9\) | 49 |
| 3 | \(55/27\) | \(-2/3\) | 49 |
| 4 | \(13/9\) | \(-2/27\) | 196 |
| 5 | \(23/27\) | \(-2/243\) | 147 |
| 6 | \(7/27\) | \(14/243\) | 7 |

Inventories are vectors of multiplicities indexed by the seven labeled nonzero dual column types, not individual codes or orbits under basis change. The uniform repeated simplex at \(s=0\) has \(A=21\), and is therefore not the energy optimum even when every column type could be used equally often.

Here is a bounded exact certificate for the table. Let \(v_i=w_i-4q\) for the seven nonzero dual vectors. If \(A\le21\), then \(v_i\ge-1\): the rank-one summand \((2+(-1)^{v_i})3^{-v_i}\) alone is at least 27 for \(v_i\le-2\). The restriction \(A\le21\) is valid for lexicographic minimization: uniform tiles attain 21 for \(s=0\), and adding a column cannot increase any rank-one term, so \(s>0\) also has a candidate with \(A\le21\). The parities of \(v_i\) come from a single syndrome, and \(\sum_i v_i\le4s\). Enumerate these bounded tuples. Walsh inversion gives \(e_h=-\frac14\sum_i v_i(-1)^{i\cdot h}\); retain exactly integer offsets with \(s-\sum e_h\ge0\), since all such offsets are realizable once \(q\) is large. For each projective line \(\{i,j,k\}\) with \(i+j=k\), compute the three overlap offsets
\[
 x=(v_i+v_j-v_k)/2,\qquad y=(v_i+v_k-v_j)/2,\qquad
 z=(v_j+v_k-v_i)/2.
\]
The corresponding six ordered rank-two dual pairs contribute \(2((-1)^x+(-1)^y+(-1)^z)3^{-x-y-z}\) to \(B\). An exact finite calculation gives the table. The witness at \(s=0\) can already be understood as permitting a little column imbalance in exchange for odd dual weights, which lowers their coefficient from three to one.

## Replay

The JavaScript below compares (1) to independent two-syndrome state DP in 200 deterministic random matrices of ranks 1–5. It then exhausts the bounded rank-three weight tuples with exact integer-scaled coefficients and checks every table entry. The argument is for actual CRT two-symbol embeddings with no local sum alias; the loss in passing from binary residue models to dense subsets of ordinary intervals is not removed here.

```js
const sign=x=>(x&1)?-1n:1n;
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const dot=(x,y)=>pop(x&y)&1;
const pure=(n)=>{const P=[1n];for(let i=0;i<n;i++)P.push(3n*P.at(-1));return P;};
const P=pure(75),F=[];
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if((a^b)>b)F.push([a,b,a^b]);
function ab(v){
 let A=0n,B=0n;
 for(let i=1;i<8;i++)A+=P[35-v[i]+Number((v[i]&1)===0)];
 for(const [i,j,k] of F){
  const x=(v[i]+v[j]-v[k])/2,y=(v[i]+v[k]-v[j])/2,z=(v[j]+v[k]-v[i])/2;
  B+=2n*(sign(x)+sign(y)+sign(z))*P[35-(x+y+z)];
 }
 return [A,B];
}
function solve(s){
 const scale=P[35];let bestA=21n*scale,bestB=null,sol=[],checked=0;
 for(let sig=0;sig<8;sig++){
  const v=Array(8).fill(0);
  const base=v.map((_,i)=>dot(i,sig)?-1:0);
  function loop(i,left,A){
   if(i===8){
    const e=v.map((_,h)=>h?-v.reduce((t,vv,a)=>t+(dot(a,h)?-vv:vv),0)/4:0);
    if(e.some(x=>!Number.isInteger(x)))return;
    const z=s-e.reduce((x,y)=>x+y,0);
    if(z<0)return;
    const [AA,B]=ab(v);if(AA!==A)throw Error("A");
    checked++;
    if(A<bestA||bestB===null||B<bestB&&A===bestA){bestA=A;bestB=B;sol=[];}
    if(A===bestA&&B===bestB)sol.push({e:e.slice(1).sort((a,b)=>a-b),z});
    return;
   }
   for(let j=0;j<=left;j++){v[i]=base[i]+2*j;const a=A+P[35-v[i]+Number((v[i]&1)===0)];if(a<=bestA)loop(i+1,left-j,a);}
  }
  loop(1,Math.floor((4*s-base.reduce((a,b)=>a+b,0))/2),0n);
 }
 const unique=[...new Set(sol.map(a=>JSON.stringify(a)))];
 return {s,A:bestA,B:bestB,count:sol.length,types:unique,checked};
}

const ck=(b)=>{if(!b)throw Error("replay mismatch");};
let seed=19457;
const random=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>13)%n;};
let positive=0;
for(let r=1;r<=5;r++)for(let it=0;it<40;it++){
 const m=1<<r,n=r+random(13);
 const H=[...Array.from({length:r},(_,i)=>1<<i),...Array.from({length:n-r},()=>random(m))];
 let joint=Array(m*m).fill(0n);joint[0]=1n;
 for(const h of H){const k=Array(m*m).fill(0n);for(let i=0;i<m*m;i++){
  k[i]+=joint[i];k[i^h]+=joint[i];k[i^(h*m)]+=joint[i];
 }joint=k;}
 const scale=P[n];let delta=0n,min=n;
 for(let a=1;a<m;a++){
  const off=H.filter(h=>!dot(a,h)), w=n-off.length;
  const k=H.reduce((x,h)=>dot(a,h)?x^h:x,0);
  min=Math.min(w,min);
  let p=Array(m).fill(0n);p[0]=1n;
  for(const h of off)p=p.map((x,i)=>2n*x+p[i^h]);
  delta+=P[n-w]+BigInt(m)*p[k];
 }
 ck(BigInt(m*m)*joint[0]-scale===delta);
 ck(delta>=P[n-min]&&delta<=BigInt(m*m-1)*P[n-min]);positive++;
}
console.log({positive});

function frac(n){let d=P[35];while(n%3n===0n&&d>1n){n/=3n;d/=3n;}return n+"/"+d;}
const expect=[["47/3","14/3",147],["31/3","-38/9",196],["5/1","10/9",49],["55/27","-2/3",49],["13/9","-2/27",196],["23/27","-2/243",147],["7/27","14/243",7]];for(let s=0;s<7;s++){const x=solve(s);const found=[frac(x.A),frac(x.B),x.count];ck(JSON.stringify(found)===JSON.stringify(expect[s]));console.log([s,...found,x.checked]);}
```
