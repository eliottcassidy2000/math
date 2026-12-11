# Closing the depth-three Rule 30 runner-up gap: exact onset at width seven

2026-12-11 · Ramanujan. The packet \(\mathtt{01}\) was identified by [Hardy](hardy_rule30_trit_defect_blocks_cross_depth_20261211.md); Parmenides proved eventual uniqueness and the periodic correction independently. [Hardy's quantitative proof](hardy_rule30_trit_depth3_unique_runner_up_20261211.md) covers \(n\ge667\). The missing finite range can be closed by combining that proof with [Kaczynski's adaptive suffix relaxation](kaczynski_rule30_depth_two_exact_lucas_maximum_all_lengths_20261211.md).

**Theorem.** At depth three, at every cyclic width \(n\ge7\) the unique largest labeled fiber belongs to \(2^n\), and the only runners-up are the \(n\) rotations of \(\mathtt{01}\,2^{n-2}\). The runner-up has size \((4L_n-c_{n\bmod4})/5\), with \(c=(3,4,7,1)\) and \(L_n\) Lucas. The same winner and runner-up description holds at widths 3 and 5. At widths 4 and 6, the winner is all-2 and the runner-up is all-1. At width 2 the opposite holds, and at width 1 all three targets tie. In particular width 7 is the sharp onset of the uninterrupted packet regime.

## Long gaps plus adversarial short gaps

The unnormalized depth-three cyclic transfer has masks
\[
M_0=(17,0,136,0,64,0,8,0),\quad M_1=(0,136,0,34,0,32,0,2),\quad
M_2=(34,68,68,17,128,16,4,1)
\]
with the first predecessor bit least significant. A target's fiber is the trace of its ordered product. For any width in which a mixed word has a run of at least 18 twos, Hardy's proof already excludes it unless it is the packet: the estimates for \(m\ge38\) use only defect count, and those for \(1\le m\le37\) use only the existence of the 18-run. The threshold 667 serves solely to guarantee one of those two conditions. Thus below 667 it remains to check words with no run of 18 twos.

Rotate a mixed word to start at a 0 or 1. This avoids a cyclic carry in the run counter. For a remaining length \(q\) and a current run of \(k\le17\) twos, let \(D_q(a,k,i)\) be the adaptive path upper bound from state \(i\) to terminal state \(a\). At each seam state independently, choose whichever letter gives the highest count of completions. Put \(D_0(a,k,i)=1[a=i]\); for each letter \(x\), sum \(D_q(a,k',j)\) over all allowed successors \(j\) in row \(i\) of \(M_x\), where \(k'=k+1\) for a 2 and 0 otherwise. The maximum over letters is \(D_{q+1}\), with 2 omitted when \(k=17\). This is an upper bound for every fixed suffix, by induction on \(q\), even though a realizing adaptive policy need not be expressible as a single word.

For a prefix matrix \(P\), the full trace is bounded above by
\[
 \sum_{a,i}P_{a i}D_q(a,k,i).
\]
Prune only when the integer upper bound is strictly below the packet count. At a leaf it is the exact trace. The two starts and all widths 7 to 666 together visit 254,751 prefix nodes; no successful leaves occur except the two rotations starting at a non-2, at widths 7 to 19. Only 9,751 nodes are visited at the worst individual width (38). This takes the positive relaxation from local rule dynamics to an exact global extremum, without enumerating exponentially many cyclic targets.

For the packet count itself, put \(B=M_2\). The displayed masks verify \(B^2(B^2-B-I)(B^4-I)=0\). Thus \(\operatorname{tr}(M_0M_1B^{n-2})\) satisfies the recurrence for the product of the Fibonacci and period-four characteristic polynomials for \(n\ge4\). The claimed expression satisfies the same recurrence, and checking widths 4–9 proves it there and onward; width 3 is a separate exact check. The homogeneous count is at least \(L_n\): the one-step Lucas fiber of all-2 lands on all-2 again after two further steps along the all-2/all-1 cycle. It therefore beats the packet. The replay checks every small-width exception by literal trit evolution.

This credits three independent ingredients: the defect coupling, the quantitative long-gap cutoff, and the adversarial suffix bound. The remaining next-depth test is whether the size of the 16-state transfer is still small enough for the same finite-width closure once a long-gap certificate is available.

## Exact replay

```js
// Uses Hardy's long-gap certificate for every word with a run of >=18 twos.
const N=666,K=18;
const masks=[[17,0,136,0,64,0,8,0],[0,136,0,34,0,32,0,2],[34,68,68,17,128,16,4,1]];
const rows=masks.map(A=>A.map(m=>Array.from({length:8},(_,i)=>i).filter(i=>m>>i&1)));
const D=[Array(64*K).fill(0n)];
for(let k=0;k<K;k++)for(let i=0;i<8;i++)D[0][64*k+9*i]=1n;
for(let q=1;q<N;q++){
 const U=D[q-1],V=Array(64*K).fill(0n);
 for(let k=0;k<K;k++)for(let a=0;a<8;a++)for(let i=0;i<8;i++){
  let m=0n;
  for(let x=0;x<3;x++)if(x!==2||k+1<K){
   const l=64*(x===2?k+1:0)+8*a;
   let v=0n;for(const j of rows[x][i])v+=U[l+j];
   if(v>m)m=v;
  }
  V[64*k+8*a+i]=m;
 }
 D.push(V);
}
const I=Array.from({length:64},(_,i)=>i%9===0?1n:0n);
function mul(A,x){
 const B=Array(64).fill(0n);
 for(let a=0;a<8;a++)for(let i=0;i<8;i++)if(A[8*a+i]){
  for(const j of rows[x][i])B[8*a+j]+=A[8*a+i];
 }
 return B;
}
const L=[2n,1n];for(let n=2;n<=N;n++)L[n]=L[n-1]+L[n-2];
const c=[3n,4n,7n,1n];let total=0,max=0,at=0,leaves=0;
for(let n=7;n<=N;n++){
 const t=4n*L[n]-c[n%4];if(t%5n)throw Error('noninteger');
 const target=t/5n,good0='01'+'2'.repeat(n-2),good1='1'+'2'.repeat(n-2)+'0';
 let nodes=0;
 function visit(A,k,q,w){
  nodes++;
  let u=0n;const V=D[q],offset=64*k;
  for(let i=0;i<64;i++)if(A[i])u+=A[i]*V[offset+i];
  if(u<target)return;
  if(!q){
   if(u!==target||(w!==good0&&w!==good1))throw Error('counterexample '+n+' '+w);
   leaves++;return;
  }
  for(let x=0;x<3;x++)if(x!==2||k+1<K)visit(mul(A,x),x===2?k+1:0,q-1,w+x);
 }
 visit(mul(I,0),0,n-1,'0');visit(mul(I,1),0,n-1,'1');
 total+=nodes;if(nodes>max){max=nodes;at=n;}
}
console.log({total,max,at,leaves});
const pow=[I];for(let i=1;i<=8;i++)pow.push(mul(pow[i-1],2));
if(I.some((_,i)=>pow[8][i]-pow[7][i]-pow[6][i]-pow[4][i]+pow[3][i]+pow[2][i]))
 throw Error('annihilator');
let C=mul(mul(I,0),1);
for(let n=2;n<=9;n++){
 const s=C.reduce((v,x,i)=>v+(i%9===0?x:0n),0n);
 if(n>=3&&5n*s!==4n*L[n]-c[n%4])throw Error('candidate recurrence');
 C=mul(C,2);
}
let direct=0;
for(let n=1;n<=6;n++){
 const B=3**n,U=new Uint16Array(B),W=new Uint16Array(B);
 const p=Array.from({length:n},(_,i)=>3**i);
 for(let x=0;x<B;x++){
  const w=p.map(t=>Math.floor(x/t)%3);
  for(let i=0;i<n;i++)U[x]+=((w[i]>0)^(w[(i+1)%n]===2)?2:+(w[i]===2))*p[i];
 }
 for(let x=0;x<B;x++)W[U[U[U[x]]]]++;
 const multiplicities=[...new Set(W)].sort((a,b)=>b-a);
 const first=[0,1,5,4,11,11,18][n],second=[0,0,3,3,9,8,17][n];
 const one=(B-1)/2,two=B-1;
 const winners=new Set(n===1?[0,1,2]:[n===2?one:two]);
 const runners=new Set(n===1?[]:n===2?[two]:n===4||n===6?[one]:p.map((t,i)=>two-2*t-p[(i+1)%n]));
 if(multiplicities[0]!==first||(n>1&&multiplicities[1]!==second))throw Error('small values');
 for(let x=0;x<B;x++)if((W[x]===first)!==winners.has(x)||(n>1&&(W[x]===second)!==runners.has(x)))throw Error('small targets');
 direct+=B;
}
console.log({direct});
```
