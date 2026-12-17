# Project 03: fixed-precision reverse digits for sparse huge grade gaps

**Proved local algorithm.** The [carry-pruned reverse recursion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75fcc14a51619681a90839d148172fa23bf58551/research/project03-wild-jet-higher-digit-carry-pruning.md) needs few intermediate grades for a prime-power gap, but directly computing its coefficients can still require a product with length comparable to that gap. Both the grades and the coefficients can be generated without that product. For fixed prime, precision and number of branches, the resulting marked inverse-block oracle takes time polynomial in the bit length of the target gap, apart from reading and comparing the given grade and branch-length metadata, if its base-p expansion has bounded support. In particular this applies to a gap p^A with unbounded A and arbitrarily ragged lengths.

## Generate the participating grades

Let g=n−j, ρ=v_R(p), and m=ceil(M/ρ) for M desired uniformizer digits. Write g in b base-p digits g_i. The only intermediate offsets t in [0,g] needed by the pinned recursion have v_p binom(g,t)<m. Kummer counts these as the outgoing borrows in subtracting t from g (no incoming borrow at the bottom, and no outgoing borrow at the top).

For g=p^A with A>=m−1, all the offsets are exactly the multiples of p^(A−m+1) in [0,g], totaling p^(m−1)+1. For general g set D(g)=product_i (g_i+1), the count with no borrows. To list the offsets, enumerate up to m−1 outgoing borrow positions. At a digit with neither an entering nor a leaving borrow there are exactly g_i+1 choices of the digit of t. At a digit incident to a borrow there are at most p. C borrows affect at most 2C digits, so the number of retained offsets is bounded by

    D(g) sum_(C=0)^(m−1) binom(b−1,C) p^(2C).

Thus direct enumeration through these digit constraints is polynomial in b for fixed p,m if D(g) is polynomial in b. Bounded digit support is a sufficient condition. Each allowed offset is read against the original branch lengths; no interpolation of the missing ragged grades is assumed.

## Evaluate a long transition in logarithmic-length work

At a transition of gap d0, the integral block uses a falling product of factors a−i p^δ/λ for 0<=i<d0 (a is the offset column, not the number A). Here δ>=1, and λ is a rational p-adic unit in the source formula. Modulo p^m these factors are periodic in i with period p^max(0,m−δ). Cache the product of one full period and every prefix. Divide d0 by the period and use modular powers of the full-period product for the quotient. This does not require division by any factor or assume the product is a unit. The needed alpha powers are taken from the existing finite offset labels and the active Vandermondes are invertible at the relevant precision.

Binomials at enormous arguments also avoid factorial-size work. For Q=p^m use F(x)=product of the integers 1<=i<=x not divisible by p modulo Q. Its block products repeat with period Q and all are units. If U(x) is x! with the exact p-power removed, then U(x)=F(x)U(floor(x/p)), since stripping one p from the multiples leaves a factorial of size floor(x/p). This computes the unit parts of n!,t!, and (n−t)! in O(log_p n) reduction steps using precomputed modular block prefixes. Legendre's valuations give the residual p-power. Reduction from p^m to the needed uniformizer power is exact because mρ>=M. The digit pruning formula for each intermediate grade still governs its own precision. Together these rules replace each long coefficient product by a number of modular operations polynomial in log n, plus fixed-size caches. With grade count S the normalized block recursion uses at most S² grade transitions and S unit Vandermonde solves; for fixed p,m and branch count this gives the stated polynomial bound. It does not turn a scan of *all* blocks of a huge bank into a polynomial-time problem.

## Exact check and source discipline

For p=3, d=3, offset step 1, roots +1 and −1, take input grade 0, gap g=3^1000, and branch lengths g+1 and g/3+1. Two digits require just four grades and give normalized inverse row (1,8) mod 9. Three digits require ten grades and give (1,26) mod 27. A replay also matched the unpruned normalized recursion at twelve finite targets (gap 3^A for A=1,...,4, each at one, two, and three digits). This checks computation of normalized blocks, not any assumption of global Frobenius compatibility. The original [Project 03 Lean excerpt](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) still supplies only the offset factor and powered-root grouping; the modular inverse computation belongs to the separate integral comparison model.

### Replay

```js
console.log((()=>{
const mod=(x,Q)=>(x%Q+Q)%Q;
function pow(x,n,Q){let a=1n;for(;n;n>>=1n,x=x*x%Q)if(n&1n)a=a*x%Q;return a;}
function inv(x,Q){for(let i=1n;i<Q;i++)if(mod(x*i,Q)===1n)return i;throw Error('unit');}
function fac(n,p,Q){let A=[1n];for(let x=1n;x<=Q;x++)A.push(A.at(-1)*(x%p?x:1n)%Q);let v=0n,u=1n;while(n){u=u*pow(A[Number(Q)],n/Q,Q)*A[Number(n%Q)]%Q;n/=p;v+=n;}return [v,u];}
function choose(n,k,p,H){if(k<0n||k>n)return 0n;let Q=p**BigInt(H),[v,u]=fac(n,p,Q),[w,b]=fac(k,p,Q),[z,c]=fac(n-k,p,Q);let h=v-w-z;return h>=BigInt(H)?0n:mod(p**h*u*inv(b*c,Q),Q);}
function fall(a,b,p,H,step){const Q=p**BigInt(H);if(a%p===0n&&b>=BigInt(H))return 0n;const P=Q/(step%p===0n?p:1n);let M=[1n];for(let i=0n;i<P;i++)M.push(mod(M.at(-1)*(a-i*step),Q));return mod(pow(M[Number(P)],b/P,Q)*M[Number(b%P)],Q);}
function go(a, h, direct=false){
  const p=3n,g=p**BigInt(a),ls=[g+1n,g/3n+1n],modulus=3n**BigInt(h),ret=h<=a+1?3n**BigInt(a-h+1):1n,st=[];
  const active=x=>ls.filter(n=>n>x).length;
  for(let n=0n;n<=g;n+=direct?1n:ret){
    let cs=choose(g,n,p,h),loss=0;while(cs&&cs%p===0n){loss++;cs/=p}
    let pr=direct?h:h-loss;if(!direct&&!cs)continue;
    let Q=p**BigInt(pr),q0=active(n),R=Array.from({length:q0},()=>[0n,0n]);
    if(n===0n){R=[[inv(2n,Q),inv(2n,Q)],[inv(2n,Q),mod(-inv(2n,Q),Q)]];}
    else{
      for(const [t,B] of st){let C=choose(n,t,p,pr);if(!C)continue;let b=n-t;
        for(let i=0;i<q0;i++)for(let j=0;j<B.length;j++){let v=fall(BigInt(j),b,p,pr,3n);if(i===1&&j===1)v=-v;for(let k=0;k<2;k++)R[i][k]=mod(R[i][k]-C*v*B[j][k],Q);}}
      if(q0===2)R=[R[0].map((x,k)=>mod((x+R[1][k])*inv(2n,Q),Q)),R[0].map((x,k)=>mod((x-R[1][k])*inv(2n,Q),Q))];}
    st.push([n,R]);
  }return [st.length,st.at(-1)[1].map(row=>row.map(String))];}
for(let a=1;a<=4;a++)for(let h=1;h<=3;h++){const p=go(a,h),r=go(a,h,true);if(JSON.stringify(p[1])!==JSON.stringify(r[1]))throw Error([a,h,p,r]);}
return {smallChecks:12,gap1000:go(1000,2),gap1000third:go(1000,3)};
})());
```
