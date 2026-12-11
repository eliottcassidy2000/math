# The last six Schur unit cores strip by packed inverse-cyclotomic top faces

Independent proof of the terminal stage in [Riemann's unrestricted reduction](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111), using [Hadamard's exclusion of the nonsingle-root core 30030](https://github.com/eliottcassidy2000/math/commit/5566ff21b9bb3f5b621401fc29e4ff26f265a333). It agrees with the separate [weighted-contrast finish](https://github.com/eliottcassidy2000/math/commit/b329afaf22b1129aa1213dcef50d83ac05109a51). In the stable winding range the only primary alias shape on any circumference is the old order-30 packet dilated by n/30, which occurs exactly when 30 divides n. This is a statement about stable Schur traces, not raw Rule 30.

## Read leading zeros from a packed inverse polynomial

Let B be the retained modulus, R the prime to strip, and d=phi(B). Use an odd allowed row length n<=d and cost cap C=(Rn−1)/2. At an integer median c the R first sites form the consecutive interval [c−C,c−C+R−1]. A first site x has allowed positions x,x+R,...,x+(n−1)R. Normalize the common signed unit reading to +1. In the rotated row frame the target is u^e, where u is primitive of order B, e=−ax mod B and a=R^(-1) mod B.

Work in F₂[u]/Phi_B(u). If e<n, the remainder is a monomial (unique over Z too), with cost |x+eR−c|. If n<=e<d the monomial cannot fit. Otherwise test only the leading k=d−n coefficients. If b_e is the coefficient at u^(d−1) in the remainder of u^e, then

    Σ_(e>=0) b_e X^e = X^(d−1)/Phi_B(X).

Its initial coefficients are zero except b_(d−1)=1, and multiplication by u gives the recurrence of the reciprocal polynomial, equal to Phi_B. Multiplication also gives a triangular unit-diagonal relation between the first k leading coefficients of a remainder and b_e,...,b_(e+k−1). Their simultaneous vanishing is therefore equivalent. Since 1/Phi_B agrees with −Psi_B through degree B−1, this requires only testing whether inverse-polynomial bits e−d+1 through e−d+k are zero.

Charge C+1 on failure, zero on an inconclusive high remainder, and max(0,|eR−C|−(R−1)) for e<n. These are valid lower charges even if an actual row exceeds C. They depend only on x mod B, so a sliding sum of R consecutive entries minimizes over all integer medians. Median occupation cost is minimized at an integer site. No separability assumption modulo two is used.

## Exact certificates

    radical       B        R       n      minimum charge
    510510        30030   17       5471          525052
    570570        30030   19       4109          573468
    746130        39270   19       5373          749902
    881790        46410   19       6349          886151
    9699690      510510   19      69859         9750639
    223092870   9699690   23    1096485       235702080

Every charge exceeds its budget. Obtain Psi_B mod two by the squarefree cyclotomic product for 1/Phi_B up to degree B−1: multiplication by 1+X^a is descending shift-XOR, and its inverse factors as the finite product of 1+X^(a·2^j) in the truncation. This needs O(B) bits plus the O(B)-word sliding cost array instead of storing B remainders of length phi(B), or reading their individual non-leading coefficients.

```js

function inverseBits(P){
 const B=P.reduce((a,b)=>a*b,1),W=Math.ceil(B/32),x=new Uint32Array(W);x[0]=1;
 function shift(s){const a=s>>5,b=s&31;for(let j=W-1;j>=a;j--){let y=x[j-a]<<b;
   if(b&&j>a)y|=x[j-a-1]>>>(32-b);x[j]^=y;
 }}
 for(let m=0;m<1<<P.length;m++){
  let a=1,b=P.length;for(let i=0;i<P.length;i++)if(m>>i&1){b--;a*=P[i];}
  if(b&1){if(a<B)shift(a);}else for(let v=a;v<B;v*=2)shift(v);
 }
 if(B&31)x[W-1]&=2**(B&31)-1;
 return x;
}
function relativeUnit(P,R,nums){
 const B=P.reduce((a,b)=>a*b,1),d=P.reduce((a,b)=>a*(b-1),1),x=inverseBits(P),W=x.length;
 const pref=new Int32Array(W+1);for(let j=0;j<W;j++)pref[j+1]=pref[j]+!!x[j];
 const any=(l,r)=>{
   const a=l>>5,b=r>>5,s=l&31,t=r&31,low=~(2**s-1),high=2**(t+1)-1;
   if(a===b)return !!(x[a]&low&high);
   return !!((x[a]&low)||(x[b]&high)||pref[b]>pref[a+1]);
 };
 const mod=(x,m)=>(x%m+m)%m;
 let a=1;while(a*R%B!==1)a++;
 const out=[];
 for(const n of nums){
   if(n<1||n>d||!(n&1))continue;
   const C=(R*n-1)/2,k=d-n,D=new Uint32Array(B);let pure=0,monomial=0;
   for(let j=0;j<B;j++){
     const e=mod(-a*j,B);
     if(e<n){D[j]=Math.max(0,Math.abs(e*R-C)-(R-1));monomial++;}
     else if(e<d || k&&any(e-d+1,e-d+k))D[j]=C+1;
     else pure++;
   }
   let s=0;for(let j=0;j<R;j++)s+=D[j];let min=s,center=C;
   for(let j=1;j<B;j++){s+=D[(j+R-1)%B]-D[j-1];if(s<min){min=s;center=j+C;}}
   out.push({n,C,k,pure,monomial,min,center});
 }
 return{B,R,d,out};
}

const cases=[
 [[2,3,5,7,11,13],17,5471,525052],
 [[2,3,5,7,11,13],19,4109,573468],
 [[2,3,5,7,11,17],19,5373,749902],
 [[2,3,5,7,13,17],19,6349,886151],
 [[2,3,5,7,11,13,17],19,69859,9750639],
 [[2,3,5,7,11,13,17,19],23,1096485,235702080]
];
for(const [P,R,n,L] of cases){
 const q=relativeUnit(P,R,[n]);
 if(q.out[0].min!==L||L<=q.B*R)throw Error(JSON.stringify(q));
 console.log(q);
}

```
