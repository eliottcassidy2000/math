# Lag-four Rule 30: every free-bit bias has its own determinant weight

**PROVED.** Keep the two-bit terminal right guard and \(d\ge1\) free earlier right bits in [Nemenyi's lag-four probability square](rule30_lag_four_probability_clock_exact_smith_fibonacci_rank_20261211.md). Replace the \(d+1\) fair hidden bits \(y_i\) by independent weights \(A_i\) for zero and \(B_i\) for one, and let \(S_i=A_i+B_i\). Take positive integer weights, or positive real weights for the determinant formula. The \(2^d\times2^d\) probability matrix \(P\) is the cleared matrix \(M\) divided by \(\prod_{i=0}^d S_i\). Independently of the guard, writing \(\alpha_i=A_i/S_i\), one has
\[
 |\det P|=(\alpha_0\alpha_d)^{2^{d-1}}
       \prod_{i=1}^{d-1}\alpha_i^{\,3\cdot2^{d-2}}.
\]
In particular near the all-one hidden tape the weak directions have a genuine numerator obstruction; clearing the denominators alone does not restore invertibility at primes dividing the zero weights. The uniform formula is \((1-p)^{(3d+1)2^{d-2}}\) for one-probability \(p<1\). Interior hidden sites have \(3/2\) times the log-determinant effect of either endpoint.

At a prime \(\ell\) for which all \(A_i\) are units, the complete Smith exponent multiset of \(M\) follows the inhomogeneous clock
\[
 \mathcal M_d=\{v_\ell(S_d)\},\quad \mathcal Z_d=\{0\},\qquad
 \mathcal M_t=(v_\ell(S_t)+\mathcal M_{t+1})\sqcup\mathcal Z_{t+1},\quad
 \mathcal Z_t=\mathcal M_{t+1}\sqcup\mathcal Z_{t+1}.
\]
For homogeneous weights with \(v_\ell(S)>0\) this gives the same Fibonacci unit rank as at fair bias, and the exponent levels are multiplied by \(v_\ell(S)\). A different exact rank holds if all \(A_i\equiv0\pmod\ell\) and all \(B_i\) are units: \(\mathrm{rank}_{\mathbb F_\ell} M=2^{d-1}\), not the value given by extending the good-prime recursion without its unit hypothesis. These are weighted distribution statements, not zero-error capacities or properties of a biased physical tape.

## Triangular local transport, without dividing by the hidden weights

Let \(M_t\) be the cleared chart of the suffix \(t,\ldots,d-1\), and \(Z_t\) the same chart conditional on \(y_t=0\), with its fixed initial weight *not* counted. Thus \(M_d=[S_d]\), \(Z_d=[1]\). A suffix with \(n=2^{d-t-1}\) columns uses two output groups of size \(n\). In the local rule, write \(i,j,k\) for the three input bits and \(a,c\) for the two hidden bits. When \(a=1\), the expressions for the two values of \(i\) coincide:
\[
 x=k\oplus(1\oplus c\oplus j).
\]
When \(a=0\), changing \(i\) changes \(x\) exactly when \(c=0\), in the sign direction \((-1)^k\). Thus using output pair sum and bit-one columns, subtracting the \(i=0\) row from the \(i=1\) row, and normalizing the known suffix-row sign, gives triangular blocks
\[
 M_t\sim
 \begin{pmatrix}
 S_t M_{t+1}&*\\
 0&A_t A_{t+1}Z_{t+1}
 \end{pmatrix},
 \qquad
 Z_t\sim
 \begin{pmatrix}
 M_{t+1}&*\\
 0&A_{t+1}Z_{t+1}
 \end{pmatrix}.
\]
The \(A_t\) appears only if the initial hidden bit is still being summed, and \(A_{t+1}\) appears because the sign difference tests \(c=0\). The transformations use subtraction and pair sums, not a Walsh change of basis. For the determinant the starred blocks do not have to vanish. At each interior step the recursion tree has equally many \(M,Z\) nodes and total node count \(2^t\). Thus the determinant exponent of \(S_i\) is \(2^{d-1}\) at the endpoints and \(2^{d-2}\) in the interior; the exponent of \(A_i\) is \(2^{d-1}\) at the endpoints and \(3\cdot2^{d-2}\) in the interior. For \(d=1\) there are only endpoints. At each position these exponents sum to \(2^d\), giving the probability formula after clearing.

For the good-prime Smith assertion, inductively the suffix row lattice of \(M_{t+1}\) is contained in that of \(Z_{t+1}\) over \(\mathbb Z_\ell\). The starred rows are coefficient combinations of \(M_{t+1}\) and \(Z_{t+1}\): splitting by \(c\) gives \(A_{t+1}Z_{t+1}\) and \(M_{t+1}-A_{t+1}Z_{t+1}\). Since the \(A\)'s are units the starred blocks can be cleared with lower rows. The transformed left row lattices are then \(S_t M_{t+1}\subseteq M_{t+1}\), and the transformed right lattices coincide. This closes the inclusion with the same column operation for the two matrices. The Smith multiset follows by direct sums and row-unit scalings. The unit assumption is essential: at the opposite prime endpoint only the all-one hidden assignment contributes, and \(x_t=b_{t+1}\oplus b_{t+2}\) is an injective read of \(b_1,\ldots,b_{d-1}\) given the guard, with \(b_0\) not read. Thus rank is \(2^{d-1}\).

## Archive route and next obstruction

[S66](../../00-navigation/S66.md) kept source-fixed modular sheets separate from realization; the present example distinguishes the valuation of the exact determinant from the lattice of individual Smith factors. The localization step uses the elementary prime-local Smith and determinantal-divisor viewpoint in [Stanley, §2](https://math.mit.edu/~rstan/papers/snf_survey.pdf). [Hardy's inhomogeneous lag-two proof](hardy_rule30_biased_clock_prime_smith_20261211.md) suggested replacing one uniform bias by site weights, but its numerator obstruction is not the lag-four recursion above. The next exact test is the whole Smith multiset when some \(A_i\) are nonunits: the starred block can no longer be discarded just because its entries are in the \(Z\)-lattice.

## Replay

The direct weighted truth table checks 96 determinants by integer Bareiss elimination, 84 good-prime local Smith laws and 24 opposite-endpoint ranks.

```js
const local=(b,y)=>{const i=b&1,j=(b>>1)&1,k=(b>>2)&1,a=y&1,c=(y>>1)&1;return k^(i?(1^c^(j&a)):(a&(1^c^j)));};
function mat(d,g,A,B,fix=false){
 const n=1<<d;
 return Array.from({length:n},(_,b)=>{
 const row=Array(n).fill(0n);
 for(let y=0;y<2*n;y++){
   if(fix&&(y&1))continue;
   let x=0,w=1n;
   for(let t=0;t<d;t++)x|=local((b+(g<<d))>>t,y>>t)<<t;
   for(let t=+fix;t<=d;t++)w*=BigInt((y>>t&1)?B[t]:A[t]);
   row[x]+=w;
 } return row;});
}
function det(M){let A=M.map(r=>r.slice()),e=1n,sgn=1n,n=A.length;
 for(let t=0;t+1<n;t++){
  let j=t;while(j<n&&!A[j][t])j++;if(j===n)return 0n;
  if(j!==t){[A[t],A[j]]=[A[j],A[t]];sgn=-sgn;}
  const p=A[t][t];for(let i=t+1;i<n;i++)for(let k=t+1;k<n;k++)A[i][k]=(A[i][k]*p-A[i][t]*A[t][k])/e;
  for(let i=t+1;i<n;i++)A[i][t]=0n;e=p;
 }return sgn*A[n-1][n-1];}
function val(x,p){x=BigInt(x);if(!x)return 28;let e=0;while(x%p===0n){x/=p;e++;}return e;}
function smith(A,p){
 const mod=p**28n,n=A.length, red=x=>(x%mod+mod)%mod;
 const inv=x=>{let a=red(x),b=mod,u=1n,v=0n;while(b){let t=a/b;[a,b]=[b,a-t*b];[u,v]=[v,u-t*v];}return red(u);};
 A=A.map(r=>r.map(red));const out=[];
 for(let i=0;i<n;i++){
   let e=28,j0=i,k0=i;
   found:for(let j=i;j<n;j++)for(let k=i;k<n;k++){const f=val(A[j][k],p);if(f<e){e=f;j0=j;k0=k;}if(!e)break found;}
   out.push(e);if(e===28)break;
   [A[i],A[j0]]=[A[j0],A[i]];for(const R of A)[R[i],R[k0]]=[R[k0],R[i]];
   const q=p**BigInt(e),u=inv(A[i][i]/q);
   for(let j=i+1;j<n;j++){const t=red(A[j][i]/q*u);for(let k=i+1;k<n;k++)A[j][k]=red(A[j][k]-t*A[i][k]);}
 }return out;
}
let checks=0, schecks=0, rank=0;
for(let d=1;d<=6;d++)for(let guard=0;guard<4;guard++)for(let type=0;type<4;type++){
 const A=Array.from({length:d+1},(_,i)=>type===3?3:1+(i*2+type)%5);
 const B=A.map((a,i)=>type===3?1+3*i:1+(i*3+type)%7),S=A.map((a,i)=>a+B[i]),M=mat(d,guard,A,B);
 let expected=1n;for(let i=0;i<=d;i++){const e=i===0||i===d;expected*=BigInt(A[i])**BigInt(e?2**(d-1):3*2**(d-2))*BigInt(S[i])**BigInt(e?2**(d-1):2**(d-2));}
 const got=det(M);if((got<0n?-got:got)!==expected)throw Error([d,guard,type]);
 checks++;
 for(const p of [2n,3n,5n])if(A.every(a=>val(a,p)===0)){
  let x=[val(S[d],p)],y=[0];
  for(let t=d-1;t>=0;t--)[x,y]=[x.map(v=>v+val(S[t],p)).concat(y),x.concat(y)];
  x.sort((a,b)=>a-b);if(JSON.stringify(x)!==JSON.stringify(smith(M,p)))throw Error('smith');schecks++;
 }
 if(type===3){const X=smith(M,3n);if(X.filter(v=>v===0).length!==2**(d-1))throw Error('rank');rank++;}
}
console.log({checks,schecks,rank});
```
