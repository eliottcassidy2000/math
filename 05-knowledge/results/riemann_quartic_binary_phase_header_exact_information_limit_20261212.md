# One rational quartic trace with exactly the information-limit residue length

2026-12-12. [Nemenyi's field/ternary-place tradeoff](https://github.com/eliottcassidy2000/math/blob/17de71918c94054127340635a40dd78aac56e5e9/05-knowledge/results/nemenyi_quartic_tournament_trace_field_precision_tradeoff_20261212.md) encodes both orders of each marked cycle independently. At the rational endpoint we can instead make one order determine the other after a short phase header. This yields **exactly binom(n,2)−n meaningful binary residue bits**, the information-theoretic minimum for labeled tournaments up to cut switching and global reversal. It uses one quartic trace with explicitly rational weights. The statement concerns the normalized residue, not the bit length of the unreduced raw trace or tolerance of real rounding.

## Use one phase header and one bit per remaining unordered pair

Anchor 0,1 and write u₀,…,u_k for the other vertices, where k=n−3≥1. Put a₀=0 and a_i=2i−1 for 1≤i≤k. Reserve S=2k early slots and K=binom(k,2) late slots. Set L=S+K+1. Use positive weights:
- w₀₁=2^(−L); w_(0,u_i)=1; w_(1,u_i)=2^a_i.
- For u₀,u_i put w=2^(k−i).
- For each other unordered pair u_i,u_j, 1≤i<j≤k, assign a different d in {S,…,S+K−1}, and put w=2^(d−a_i). This is an integer exponent since a_i<S.

Let A be the weighted skew matrix with orientation signs, and H the orientation-independent nonsimple part of tr(A⁴). Each simple unoriented four-cycle contributes eight times its signed weight, so Q=(2^L/8)(tr(A⁴)−H) is an integer. Any cycle missing 01 disappears modulo 2^L. For u_i,u_j the two marked signs C_low and C_high multiply the powers in slots d and d+a_j−a_i. Here the lower slot is the cycle whose other edge incident to anchor 1 is 1u_i.

For a header pair (0,i) those two slots are **k−i and k+i−1**, reflecting around their common halfway point. As i varies they partition {0,…,S−1}. All have coefficient ±1. The late contribution modulo 2^(S+1) is exactly 2^S if K>0, and 0 otherwise, independent of all signs because its first coefficient is odd. Subtract the all-positive header and that known late parity, divide by 2, and read the S binary bits (using all-positive minus actual, giving 1 for a negative sign). This recovers every header sign with no overlap.

## Triangular late digits

For explanation switch into a gauge where every edge from 0 is positive, and let r_i be the sign of u_i→1. The secondary-to-primary ratio on pair i,j is −r_i r_j. Header ratios give all r_i/r₀; these determine every late ratio. For a late pair put C_e=1−r_i r_j 2^(a_j−a_i), a known odd integer. The combined term is ±C_e2^d. Subtract the decoded header and compare the remainder with Σ C_e2^d (the all-positive primary baseline). Divide their difference by 2^(S+1) modulo 2^K. What remains is
```
Σ_(e in order) b_e C_e 2^(d_e−S),    b_e∈{0,1}.
```
Read the lowest bit: oddness gives b_e, so subtract its entire known coefficient and divide by two. Induct. Carries from a secondary sign are removed as soon as its primary sign is known.

The complete signs recover the tournament in the stated quotient: in the gauge above, use global reversal followed by switching at 0 to choose r₀=+1. The ratios then determine r_i, and the primary sign on i,j is exactly r_i times the sign of u_i→u_j. Conversely all four-cycle products are invariant under switching and global reversal. There are 2^(binom(n,2)−n) classes since the cut-switch group has order 2^(n−1), and reversal acts freely modulo it (a triangle forbids reversal being a cut switch). Q always has odd parity because header slot zero is occupied. Hence only
```
(Q−1)/2  mod 2^(L−1),      L−1=S+K=binom(n,2)−n
```
is needed. Its length meets counting with equality. In fact every one of these bit strings occurs, by injectivity and equal cardinalities. No Schanuel or irrational coefficient field is involved.

To use integer weights, set G=2^L A; then Q=(tr(G⁴)−H_G)/(8·2^(3L)). Thus the residue can also be obtained with integer arithmetic and a power-of-two modulus after subtracting the known baseline. We do not claim additive error tolerance or bit recovery if the given residue itself is corrupted.

## Receipt

The replay compares the full matrix trace with the positional expression, then checks all extracted signs and the number of distinct residues. Full matrix expansion is exhaustive at orders 4 and 5, and spot-checked at 6 and 7. Decoding and class counts are exhaustive through order 6, with a further deterministic sample at order 7. No FFT, field basis, or floating-point operation affects the checked signs. Run in Node; success is silent.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
const mod=(x,d)=>((x%d)+d)%d;
function setup(n){
 const m=n-2,k=m-1,S=2*k,K=k*(k-1)/2,L=S+K+1;
 const a=Array.from({length:m},(_,i)=>i?2*i-1:0),early=[],late=[];
 const exp=Array.from({length:n},()=>Array(n).fill(0));
 const put=(i,j,v)=>exp[i][j]=exp[j][i]=v;
 put(0,1,-L);
 for(let i=0;i<m;i++)put(1,i+2,a[i]);
 for(let j=1;j<m;j++){const d=k-j;early.push([0,j,d,d+a[j]]);put(2,j+2,d);}
 for(let j=2;j<m;j++)for(let i=1;i<j;i++){
  const d=S+late.length;late.push([i,j,d]);put(i+2,j+2,d-a[i]);
 }
 return {n,m,S,K,L,a,early,late,exp};
}
const p2=x=>1n<<BigInt(x);
function decode(rec,u){
 const {m,S,K,L,a,early,late}=rec, Z=2n*u+1n;
 let B0=0n;for(const [,,l,h] of early)B0+=p2(l)+p2(h);
 const b=mod(B0+(K?p2(S):0n)-Z,p2(S+1))/2n;
 const s=Array(m).fill(1),out=[],get=j=>(b&p2(j))?-1:1;
 let star=0n;
 for(const [i,j,l,h] of early){const A=get(l),B=get(h);s[j]=-A*B;star+=BigInt(A)*p2(l)+BigInt(B)*p2(h);out.push([i,j,A,B]);}
 let BL=0n;
 const C=late.map(([i,j,d])=>{const w=1n-BigInt(s[i]*s[j])*p2(a[j]-a[i]);BL+=w*p2(d);return w;});
 let W=mod(BL+star-Z,p2(L))/p2(S+1);
 for(let e=0;e<K;e++){
  const [i,j]=late[e],b=W&1n,A=b?-1:1;out.push([i,j,A,-s[i]*s[j]*A]);W=(W-b*C[e])/2n;
 }
 return out;
}
function exactMatrix(rec,sign){
 const {n,L,exp}=rec,G=exp.map((r,i)=>r.map((a,j)=>i===j?0n:BigInt(sign(i,j))*p2(L+a)));
 let H=0n,T=0n;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  let l=0n;
  for(let k=0;k<n;k++)l+=G[i][k]*G[k][j];
  T+=l*l;
 }
 // Nonsimple walks have i=k or j=l. Count the two events, then subtract intersection.
 for(let i=0;i<n;i++){
  const ss=G[i].reduce((v,x)=>v+x*x,0n);
  H+=2n*ss*ss-G[i].reduce((v,x)=>v+x*x*x*x,0n);
 }
 const den=8n*p2(3*L);ok((T-H)%den===0n,"noninteger quotient");return (T-H)/den;
}
for(let n=4;n<=7;n++){
 const rec=setup(n),{S,K,L,a,early,late,exp}=rec,P=[];
 const at=exp.map(()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){at[i][j]=at[j][i]=P.length;P.push([i,j]);}
 const seen=new Set();
 const num=n<=6?1<<P.length:1024;
 for(let z=0;z<num;z++){
  const bits=n<=6?z:(Math.imul(z+51,1261891)&((1<<P.length)-1));
  const sign=(i,j)=>(i<j?1:-1)*((bits>>at[i][j]&1)?-1:1);
  const c=(i,j)=>sign(0,j+2)*sign(j+2,i+2)*sign(i+2,1)*sign(1,0);
  let Q=0n;
  for(const [i,j,l,h] of early)Q+=BigInt(c(i,j))*p2(l)+BigInt(c(j,i))*p2(h);
  for(const [i,j,d] of late)Q+=BigInt(c(i,j))*p2(d)+BigInt(c(j,i))*p2(d+a[j]-a[i]);
  const Z=n<=5||z<12?exactMatrix(rec,sign):Q;
  ok(mod(Z-Q,p2(L))===0n&&mod(Z,2n)===1n,"trace residue");
  const x=mod((Z-1n)/2n,p2(L-1));seen.add(x.toString());
  for(const [i,j,A,B] of decode(rec,x))ok(c(i,j)===A&&c(j,i)===B,"decoded cycle");
 }
 if(n<=6)ok(seen.size===2**(P.length-n),"information bound");
}
```
