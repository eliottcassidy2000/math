# The weighted nonagon has a sharp 1/16 arithmetic-moment threshold

2026-12-12 · Fermat. This converts [Ramanujan's complete 3-primary Smith law](https://github.com/eliottcassidy2000/math/commit/ec1c8137f170e176d4be9a42ca61969b20b976ae) and the [weighted tree polynomial](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb) into exact Haar laws and asymptotic statements for **uniform positive integer switch weights**. The latter do not follow from weak convergence of residue classes alone.

Write W(t) for the 3-adic valuation of the critical-group order, E(t) for its largest 3-primary Smith exponent, and
     
    M_lambda(N) = (1/N) sum_{1≤t≤N} 3^(lambda W(t)).

For positive lambda the exact conclusions are:

- If lambda<1/16, M_lambda converges to the finite Haar moment written below, with error O_(lambda,epsilon)(N^(16lambda−1+epsilon)).
- If lambda=1/16, M_lambda is at least (2/3)(3^(80/16)+3^(77/16)) log_3 N−O(1) and is O_epsilon(N^epsilon) for every epsilon>0. The precise critical asymptotic is not claimed.
- If lambda>1/16, M_lambda=N^(16lambda−1+o(1)). The two algebraic root balls with sixteen moving Smith factors dominate this threshold; the ball at zero has slope eleven.

The corresponding exponential-moment threshold for **the largest factor** is 1 rather than 1/16. Both log-size averages are finite: the limiting ordinary integer means of W and E are 58 and 23/6, respectively.

## Exact local law

The determinant formula yields the first coordinate below; summing Ramanujan's Smith histograms gives the same answer. His largest Smith entry yields the second. At a root c in Z_3 use k=v_3(t−c)≥3.

| t mod 27 | Type | W | E |
|---|---|---:|---:|
| units | shallow | 31 | 3 |
| 3 | shallow | 109 | 5 |
| 6,15 | shallow | 88 | 4 |
| 9 | shallow | 112 | 5 |
| 0 | c=0 | 90+11k | k+3 |
| 24 | c=−3 | 82+3k | k+2 |
| 12 | c=−3/2 | 93+8k | k+3 |
| 18 | 23c²+102c+108=0 | 80+16k | k+3 |
| 21 | other quadratic root | 77+16k | k+3 |

Each fixed k shell in a root ball has Haar mass (2/3)3^(−k). Let (B_i,m_i) be the five displayed order offset/slope pairs. The probability generating function of W is exactly
     
    G(z) = (2/3)z^31 + ( z^109 + 2 z^88 + z^112 )/27
          + (2/81) sum_i z^(B_i+3m_i) / (1−z^m_i/3),

on its convergence disk |z|<3^(1/16). Thus the finite moment is G(3^lambda). For integer r≥6 the exact tail of E is 13/3^(r−2). For W the exact high tail (r≥129 suffices) is the sum of 3^(−ceil((r−B_i)/m_i)) over all five roots, not a smooth power law. The two quadratic terms carry distinct offsets even though their slopes agree. The means follow directly from these laws: conditional on a given root ball the mean depth is 7/2.

## Why the Haar threshold is also the integer threshold

A shell at depth k is a difference of two nested residue classes, so its number of positive integers through N is N(2/3)3^(−k)+O(1) with absolute error at most two. The issue in treating growing moments is that a single deep quadratic approximation could outweigh a bounded sampling error. For every epsilon>0 there is a constant C_epsilon such that for every listed center c and positive integer t,
     
    v_3(t−c) ≤ (1+epsilon)log_3 t + C_epsilon.

For the rational centers this is immediate from the size of a nonzero rational numerator. For a quadratic center use the [p-adic Subspace Theorem, Schlickewei's formulation in Evertse's notes, Theorem 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf#page=1), on the primitive vector (t,1). Take forms X,Y at infinity and X−cY,Y at 3. Both pairs are independent and algebraic. Their product of absolute values is t|t−c|_3. Each proper rational subspace contains at most one point on Y=1, so |t−c|_3≥C'_(epsilon) t^(−1−epsilon) apart from finitely many points absorbed by the constant. Each quadratic center is irrational, and no rational center is a positive t.

Hence for t≤N it suffices to sum shells through K=(1+epsilon)log_3 N+O_epsilon(1). Putting A=lambda m_i, the contribution of residue-count errors to the mean is at most O_lambda(N^(-1)3^(A K)), and the Haar tail when A<1 is O_lambda(3^((A−1)K)). This proves subcritical convergence with the stated rate after adjusting epsilon. Replacing an exponential by the linear shell value gives convergence of the ordinary W and E means, with O(log² N/N) error by the same counting argument. For E use the slope 1 in all five balls; it gives the separate threshold 1.

At the critical moment keep only the two quadratic balls and k through floor(log_3 N). The exact geometric probabilities give (2/3)(3^(80/16)+3^(77/16)) per depth, while the accumulated residue-count error is bounded because the weights grow like 3^k. For an upper bound the expected portion through K is O(log N), and the residue-count error is O_epsilon(N^epsilon). At a supercritical moment a single quadratic shell at k=floor(log_3 N)−2 has the required order N^(16lambda−1) after division by N; for example one entire modulus-3^(k+1) block already contains two shell residues. Summing to K as above gives the matching upper exponent with arbitrary epsilon. These are arithmetic averages over weights, not prime-gap frequency claims or statements about the Habiro category.

## Independent replay

Use the Cauchy modular-grounded elimination construction to check the order valuation and largest exponents against the shell laws for 270 weights. The determinant valuation is checked independently of the individual largest factors.

```js
const f=x=>(x%3+3)%3, V=[[1,0],[0,1],[1,1],[1,2]];
const S=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]).flatMap(([x,y])=>V.flatMap((_,d)=>V.flatMap((_,e)=>e===d?[]:[[x,y,d,e]])));
const ID=new Map(S.map((x,i)=>[x.join(),i]));
function weights(t){
 return S.slice(0,-1).map(([x,y,d,e],i)=>{
  const r=Array(107).fill(0);r[i]=4+t;
  const j=ID.get([x,y,e,d].join());if(j<107)r[j]=-t;
  for(let h=1;h<=2;h++)for(let g=0;g<4;g++)if(g!==d&&g!==e){const j=ID.get([f(x+h*V[d][0]),f(y+h*V[d][1]),d,g].join());if(j<107)r[j]=-1;}
  return r;
 });
}
function smith(t,k=10){
 const m=3**k,mod=x=>((x%m)+m)%m; const A=weights(t).map(r=>Int32Array.from(r,mod)),N=A.length,h=[];
 const p=[1];for(let i=1;i<=k;i++)p.push(p.at(-1)*3);
 const val=n=>{if(!n)return k;let j=0;while(n%3===0){j++;n/=3;}return j;};
 function inv(a){let r=m,b=0,c=1;while(a){const q=Math.floor(r/a);[r,a]=[a,r%a];[b,c]=[c,b-q*c];}return mod(b);}
 for(let n=0;n<N;n++){
  let v=k, I,J;
  select:for(let i=n;i<N;i++)for(let j=n;j<N;j++){const w=val(A[i][j]);if(w<v){v=w;I=i;J=j;if(!v)break select;}}
  if(v===k){h.push(...Array(N-n).fill(k));break;}
  [A[I],A[n]]=[A[n],A[I]];if(J!==n)for(const a of A)[a[J],a[n]]=[a[n],a[J]];
  const pp=p[v],a=A[n],c=inv(a[n]/pp);
  for(let j=n;j<N;j++)a[j]=mod(c*a[j]);
  for(let i=n+1;i<N;i++){const w=A[i][n]/pp;if(w)for(let j=n;j<N;j++)A[i][j]=mod(A[i][j]-w*a[j]);}
  h.push(v);
 }
 const ans={};for(const j of h)if(j)ans[j]=(ans[j]||0)+1;return ans;
}

const v3=n=>{if(n===0)return 99;let v=0;while(n%3===0){v++;n/=3}return v};
const P=t=>23*t*t+102*t+108,Q=u=>23*u*u+34*u+12;
function lift3(f,u,start,n){let m=3**start;for(let k=start;k<n;k++){const d=[0,1,2].find(d=>f(u+d*m)%(3*m)===0);if(d===undefined)throw Error('hensel');u+=d*m;m*=3;}return u;}
function roots(k){
 const m=3**k;
 return [0,m-3,((m-3)/2),3*lift3(Q,0,1,k-1),3*lift3(Q,1,1,k-1)];
}

const sum=x=>Object.entries(x).reduce((s,[e,n])=>s+Number(e)*n,0);
const detval=t=>31+11*v3(t)+3*v3(t+3)+8*v3(2*t+3)+16*v3(P(t));
const B=[90,82,93,80,77], M=[11,3,8,16,16], Z=[3,2,3,3,3];
const small={3:[109,5],6:[88,4],9:[112,5],15:[88,4]};
function theory(t){const n=(t%27+27)%27;if(t%3)return [31,3];
 if(small[n])return small[n];
 const r=roots(10);const i=r.findIndex(x=>Math.abs((t-x)%27)===0),k=v3(t-r[i]);
 if(k<3||k>=10)throw Error('range');
 return [B[i]+M[i]*k,Z[i]+k];
}
let n=0;
for(let t=1;t<=270;t++){
 const b=theory(t),h=smith(t,12),a=[sum(h), Math.max(...Object.keys(h).map(Number))];
 if(String(a)!==String(b)||a[0]!==detval(t))throw Error(JSON.stringify({t,b,a}));
 n++;
}
const eNumerator=(31*18+109+88+112+88)+B.reduce((s,b,i)=>s+b+3.5*M[i],0);
if(eNumerator!==27*58)throw Error('mean');
for(let r=6;r<=20;r++){
 const a=Z.reduce((s,z)=>s+3**(z-2),0);
 if(a!==13)throw Error('tail');
}
console.log({weights:n,meanValuation:eNumerator/27,meanLargestExponent:23/6});
```
