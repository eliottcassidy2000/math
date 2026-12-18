# The dyadic carry formula has no truncation gap

The [arbitrary-truncation note](./absolute-shtuka-frobenius-carry-arbitrary-truncation-smith.md) proves the Smith formula for odd p and above the dyadic range N≥3·2^(a−1)−1. The same formula actually holds on the entire dyadic range N≥2^a−1. The missing case needs X-adic annihilation in the overlap in addition to the coarse 2-adic valuation.

At level i let e=2^(i−1), B=S_(i−1), O the top Eisenstein chart with coordinate theta, and D=B/2B=O/theta^(e−1)=F₂[X]/X^(e−1); theta maps to X under this identification. The only new case is N=2e−1+rho with 0≤rho<e (the top layer's k_i=1). The base i=1 is a DVR. Write h=X^N/2. On B, h_B=4 X^rho H with H=X^(2e−1)/8 in B. Indeed multiplication by X^(2e−1) in B is divisible by 8: for i≥3 the already proved large-truncation formula in B has smallest exponent 3 at this truncation (its top ramification index is e/2); for i=2 this follows directly from B=Z₂ and X=−2. On O, h_O generates theta^(e−1+rho). Both components reduce to zero in D, so h is integral in the fiber product.

Use the same R-linear residue lift ell:O→B and shear L(o)=h_B ell(o/h_O) for R=Z₂, extending ell linearly over Q₂. If rho≤1, then 2o/h_O∈O, and L lands in 2B by elementary divisibility. Otherwise write

    L(o) = X^rho H · ell(4o/h_O).

The argument 4o/h_O belongs to theta^(e+1−rho)O, since 2O=theta^e O. Its lift modulo 2 belongs to (X^(e+1−rho)) in D. Multiplication by X^rho kills it, leaving L(o)∈2B. Thus the shear is integral throughout the gap. The split in the cited proof still applies: p h_B B⊂4B and 4O⊂h_O O, so the residue-matching linear lift of B into O descends. Padding the upper layer and restoring the common 2 now gives exactly the same top two lengths and increments the lower block by one. Recursing proves the formula everywhere claimed.

In notation N=(2^(i−1)−1)+e_i k_i+rho_i, e_i=2^(i−1), the slot counts remain e_i−rho_i of length k_i+a−i and rho_i of length k_i+a−i+1. This fills the local overlap statement, not global shtuka descent. The auxiliary replay independently checks every former-gap cut for a≤7, using enough precision to exceed every proposed Smith exponent.

```js

function sn(a,N){
 const n=2**a-1,e=n+1,M=1n<<512n, mask=M-1n; let c=1n;const P=[];
 for(let i=1;i<=e;i++){c=c*BigInt(e-i+1)/BigInt(i); P.push(c);}
 let v=Array(n).fill(0n);v[0]=1n;
 const advance=()=>{const z=v[n-1];v=[0n,...v.slice(0,-1)].map((b,i)=>(b-z*P[i])&mask);};
 for(let i=0;i<N;i++)advance();const A=[];
 for(let i=0;i<n;i++){A.push(v);advance();}
 const v2=a=>a===0n?512:(a&-a).toString(2).length-1;
 const out=[];
 for(let k=0;k<n;k++){
   let s=512,i0=k,j0=k;
   for(let i=k;i<n;i++)for(let j=k;j<n;j++){
    const u=v2(A[i][j]);if(u<s){s=u;i0=i;j0=j;}
   }
   if(s===512)throw Error("precision");
   [A[k],A[i0]]=[A[i0],A[k]];for(let i=k;i<n;i++)[A[i][k],A[i][j0]]=[A[i][j0],A[i][k]];
   out.push(s);
   const odd=A[k][k]>>BigInt(s); let inv=1n;
   for(let i=0;i<9;i++)inv=inv*(2n-odd*inv)&mask;
   for(let i=k+1;i<n;i++){
     const q=(A[i][k]>>BigInt(s))*inv&mask;
     for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]-q*A[k][j])&mask;
   }
 }
 return out;
}
function target(a,N){
 const r=[];
 for(let i=1;i<=a;i++){const e=2**(i-1),n=N-e+1,k=Math.floor(n/e),j=n%e;r.push(...Array(e-j).fill(k+a-i),...Array(j).fill(k+a-i+1));}return r.sort((a,b)=>a-b);
}

for(let a=2;a<=7;a++)for(let N=2**a-1;N<3*2**(a-1)-1;N++){const x=sn(a,N),y=target(a,N);if(x.join()!==y.join())throw Error([a,N]);}
```
