# Thirteen critical-bias certificates and a cubic high/low Rule 30 response

Let \(f_t(p)\) be the one-site probability of a 1 at depth \(t\) on a full-line iid Bernoulli-\(p\) input tape.

**FINITE-EXACT.** In every row \(1\le t\le13\), \(f_t(p)=1/2\) has exactly two interior solutions, both simple. One is \(1/2\); the other is below \(1/2\) at odd depth and above it at even depth. The endpoint-root trend is not monotone: the depth-9 root moves *away* from zero relative to depth 7, and depth 10 moves away from one relative to depth 8. This does not assert uniqueness or alternation for any later depth.

**PROVED.** For every \(t\ge0\), the cubic coefficient of \(f_{t+1}(1-q)-f_t(q)\) has a finite population formula from three-defect seeds. The unsigned coupling mismatch has an analogous cubic coefficient from finite Hamming distances. For both, the error after the cubic term is \(O((t+1)^3q^4)\), with an absolute constant.

## Exact half-interval root counts

Left permutivity at depth \(t\) makes the output equal to the leftmost input bit XOR the output with that bit fixed at zero. For each weight \(j\), let \(a_{t,j}\) be the sum of signed outputs \(1-2Y\) over the \(2t\)-bit remaining inputs of weight \(j\). Then
\[
 1-2f_t(p)=(1-2p)(1-p)^{2t}\,P_t(p/(1-p)),\qquad
 P_t(x)=\sum_{j=0}^{2t}a_{t,j}x^j.
\]
For the half-intervals \(x<1\) and \(x>1\), use \((1+z)^{2t}P_t(z/(1+z))\) and \(P_t(1+z)\) respectively. These are integer coefficient transformations. Their Descartes variation counts are respectively \((1,0)\) at odd depth and \((0,1)\) at even depth through 13; \(P_t(1)\) is nonzero and has negative sign at odd and positive at even depth. One variation implies exactly one simple positive root (or use the endpoint signs to see existence). This applies even when direct Descartes on \(P_t\) is inconclusive: depth 13 has three variations before the half-interval split. As sample approximate locations, depths 7–13 give \(0.0797583,0.914111,0.136758,0.841685,0.111532,0.885161,0.0666741\). The replay enumerates all marked inputs through depth 13. The depth-two root is the previously observed golden-bias drift zero, distinct from the pair-current transitions.

## Cubic response from seeded triples

Write the high input as \(1-Z\), with \(Z\) iid Bernoulli-\(q\). Align its first updated row with \(Z\) by one horizontal shift. In this alignment the actual seed \(U\) is
\[
 U_i=Z_i\oplus Z_{i+1}Z_{i+2}.
\]
This is the adjacent-defect coupling. For a finite set \(S\) of occupied coordinates, write \(\widetilde S\) for the support after this particular preprocessing, equivalently \(S\) with the predecessor of each adjacent pair toggled. Define \(D_t(S)\) to be the population after \(t\) Rule 30 steps from \(\widetilde S\) minus that from \(S\). In the unsigned version use instead the Hamming distance of the two aligned rows. Both definitions depend only on the relative marked positions. Put \(d_2=D_t(\{0,1\})\) and
\[
\begin{split}
d_3={}&D_t(\{0,1,2\})-2d_2\\
 &+\sum_{j=3}^{2t+1}\big[D_t(\{0,1,j\})-d_2\big]
  +\sum_{j=2}^{2t+1}\big[D_t(\{0,j,j+1\})-d_2\big].
\end{split}
\]
Then the signed probability difference, or respectively the unsigned mismatch probability, is \(d_2q^2+d_3q^3+O((t+1)^3q^4)\). The second coefficient agrees with the [independent pair-seed formula](kaczynski_rule30_endpoint_second_coefficient_two_and_three_seeds_20261211.md). For consecutive triples the transformed seed is \(\{-1,1,2\}\), not the superposition of two separate pair modifications with one spectator left untouched.

To prove the cubic coefficient, restrict to the finite observation window of \(2t+3\) input coordinates. Let \(\Delta(S)\) be the signed output difference, or unsigned mismatch, when the exact support is \(S\) there. It is zero unless some adjacent pair occurs. The coefficient of \(q^3\) in the Bernoulli average is the sum over triples of
\(\Delta(S)-\sum_{\{i,j\}\subset S}\Delta(\{i,j\})\), since each pair is counted once for every possible spectator. Enumerate triples by translation and their two gaps. If neither gap is one the contribution vanishes. The two unit gaps give the first term with two pair subtractions. Exactly one unit gap gives the two sums. Summing over translations turns each one-site difference into the seeded population difference, and each mismatch into the Hamming distance, with outside-window placements automatically contributing zero. At distance \(j>2t+1\), the spectator's forward cone is disjoint from both the ordinary and preprocessed pair cones, so its compensated contribution is zero. Finally, configurations with an adjacent pair and two more defects cost at most \(O((t+1)^3q^4)\) by a union bound. Expanding the no-other-defect factors of pairs to first order and triples to constant order has the same uniform error.

The first signed cubic coefficients are \(-2,-2,-10,8,-28,30,-66,54\); the unsigned coefficients are \(0,-2,-8,-4,-16,-10,-24,-50\). The sign change in the cubic response is not a count of coupled discrepancies. These are Bernoulli full-line statements and deterministic finite-seed population identities, not a limit theorem for the single-seed center.

## Replay

Node. The first section enumerates the exact truth tables and signs through depth 13; the second independently enumerates all supports of size at most three in the observation window and checks the signed and unsigned formulas through depth 13.

```js
const F=(m,t)=>{for(let k=0;k<t;k++)m^=(m>>>1)|(m>>>2);return m&1};
const choose=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24};
const signs=c=>c.filter(Boolean).reduce((s,x)=>[x,s[1]+Number(s[0]*x<0n)],[0n,0])[1];
const h=[];
for(let t=1;t<=13;t++){
 const n=2*t, a=Array(n+1).fill(0);
 for(let mask=0;mask<2**n;mask++)a[pop(mask)]+=1-2*F(mask<<1,t);
 const c=a.map(BigInt);h.push(a.reduce((s,x)=>s+x,0));
 const L=c.map((_,i)=>c.reduce((s,x,j)=>s+x*choose(n-j,i-j),0n));
 const U=c.map((_,i)=>c.reduce((s,x,j)=>s+x*choose(j,i),0n));
 if(signs(L)!==t%2 || signs(U)!==1-t%2 || h.at(-1)*(t%2?-1:1)<=0)throw Error(t);
}
function coefficients(t,high){
 const n=2*t+1,out=Array(4).fill(0n), all=(1<<n)-1;
 function add(mask,j,start){
  const y=F(high?all^mask:mask,t);
  for(let r=j;r<=3;r++)out[r]+=BigInt(y)*choose(n-j,r-j)*((r-j)%2?-1n:1n);
  if(j===3)return;
  for(let i=start;i<n;i++)add(mask|(1<<i),j+1,i+1);
 }
 add(0,0,0);return out;
}
function diff(S,t,unsigned=false){
 let u=0n;
 for(const i of S)u|=1n<<BigInt(i+1);
 const w=u^((u>>1n)&(u>>2n));
 function N(x){for(let j=0;j<t;j++)x=(x<<2n)^((x<<1n)|x);let z=0n;for(;x;x&=x-1n)z++;return z;}
 if(!unsigned)return N(w)-N(u);
 let a=w,b=u;for(let j=0;j<t;j++){a=(a<<2n)^((a<<1n)|a);b=(b<<2n)^((b<<1n)|b);}
 let z=0n;for(let x=a^b;x;x&=x-1n)z++;return z;
}
let delta=[], unsigned=[];
for(let t=0;t<=13;t++){
 const lo=coefficients(t,false),hi=coefficients(t+1,true);
 const c2=diff([0,1],t);
 let c3=diff([0,1,2],t)-2n*c2;
 for(let j=3;j<=2*t+1;j++)c3+=diff([0,1,j],t)-c2;
 for(let j=2;j<=2*t+1;j++)c3+=diff([0,j,j+1],t)-c2;
 if(hi[2]-lo[2]!==c2||hi[3]-lo[3]!==c3)throw Error([t,c2,c3,hi,lo]);
 delta.push(Number(c3));
 const n=2*t+3, acc=Array(4).fill(0n), all=(1<<n)-1;
 function ag(mask,j,start){
  const d=F(all^mask,t+1)^F(mask,t);
  for(let r=j;r<=3;r++)acc[r]+=BigInt(d)*choose(n-j,r-j)*((r-j)%2?-1n:1n);
  if(j<3)for(let i=start;i<n;i++)ag(mask|(1<<i),j+1,i+1);
 }
 ag(0,0,0);
 const d2=diff([0,1],t,true); let d3=diff([0,1,2],t,true)-2n*d2;
 for(let j=3;j<=2*t+1;j++)d3+=diff([0,1,j],t,true)-d2;
 for(let j=2;j<=2*t+1;j++)d3+=diff([0,j,j+1],t,true)-d2;
 if(d2!==acc[2]||d3!==acc[3])throw Error("unsigned "+t);
 unsigned.push(Number(d3));
}
console.log({h,delta,unsigned});
```
