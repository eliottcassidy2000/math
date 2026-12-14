# Degree-bound state search and two contacts per successful cached audit

**Proved.** In the binary stencil model P(0)=1, r=deg P≥1, with at most b truncated contacts, use the same optimal zero-branch bank as [the general cached-recovery theorem](https://github.com/eliottcassidy2000/math/blob/c41552aa9111869224b2988705f389b18d398ee0/research/gauss_gilbreath_one_zero_bank_adaptive_recovery_all_budgets_20261214.md). There is a deterministic recovery algorithm with the same main read cost and both of the following refinements:

1. Localization needs only r-bit states, not the period of the inverse impulse. It uses O((2s+1)br log(n+2)) non-erased extra reads (plus O((2s+1)(b+s)) audits), under s false replies and e visible erasures. The total number of retry reads for visible erasures is at most e. The constant does not contain the stencil's possibly very long inverse period.
2. At most floor(b/2) true positive cached-query audits are needed, plus at most s false positive audits. A true cache hit removes two distinct contacts before the scan resumes. In particular the two/three-contact noise rate is the same as the pin-multicover detection rate, and at most one true cache audit is needed.

These are refinements of the *adaptive* abstract tape result. No inference about real prime contacts or nonadaptive intermediate-budget recovery is made.

## 1. A period-free difference test

Write the raw state at site i as v_i=(f_i,…,f_{i−r+1}), using zeros before the tape. For contact bit c_i=(Pf)_i it satisfies v_i=A v_{i−1}+c_i e₁, where A is the companion matrix of the homogeneous recurrence. For any a<b let the transition discrepancy be
```
D(a,b)=v_b−A^(b−a)v_a.
```
If D(a,b)≠0, there is a contact in (a,b]. The identity D(a,b)=D(m,b)+A^(b−m)D(a,m) means bisection can retain a nonzero discrepancy: choose the left interval if its discrepancy is nonzero, else the right. A single-step nonzero discrepancy is exactly a contact. Powers of A can be precomputed by squaring, no knowledge of their order is necessary. A midpoint uses r raw bits, individually verified by majority and corrected for any already removed contacts. An all-zero initial state and a nonzero terminal state therefore yield a contact in O(r log(n+2)) verified raw bits. Subtract its known impulse and repeat until the terminal state is all zero.

The zero terminal state is an exact compactness certificate: the residual raw tape as a polynomial has its last r coefficients zero, so its full product by P has no terms in degrees n or above. In particular any nonzero such tape has at least two contacts, since nonconstant P with P(0)=1 cannot divide a monomial.

## 2. On a compact tape, a single true cache hit finds two contacts

Use the [cached zero-branch bank](https://github.com/eliottcassidy2000/math/blob/c41552aa9111869224b2988705f389b18d398ee0/research/gauss_gilbreath_one_zero_bank_adaptive_recovery_all_budgets_20261214.md) with d=s+1. Subtract all discovered impulses from the stored answers, verify a positive residual reply by fresh majority, and if true identify a nonzero raw endpoint. At that moment the residual is compact by the terminal audit from step 1. Partition it into consecutive blocks of r raw positions, with zero padding after n and a virtual zero block at either end. Say a block is on if any bit is 1. A known on-block can be bracketed on each side by an off-block using two binary searches maintaining unlike endpoints: no monotonicity is asserted. The left search returns adjacent off,on; the right returns adjacent on,off. The two on-blocks may be in different excursions and are ordered left-to-right.

In the left returned on-block, its first raw 1 is a true contact: its preceding r raw positions were all zero. In the right returned on-block, if its last raw 1 is at j, there is a true contact at j+r: the next r raw entries are zero, and the leading coefficient of P is 1. This index is inside the tape even if the off-block is virtual, by compactness. The locations are distinct since the two on-blocks are ordered and r≥1. Find both by direct inspection of the bounded blocks, subtract both impulses, and refresh the terminal audit. If the subtraction restores a nonzero terminal state, step 1 peels it down again before another cached query is audited.

The searches use O(r log(n+2)) verified raw bits. Each true audit charges two distinct contacts, each terminal search charges one, and each false positive audit repairs a different genuinely wrong stored answer, so it occurs at most s times. Scanning can stay lazy: no physical bank query needs to be repeated except visible erasures and the explicit verifications. When the cached bank is exhausted and corrected residual replies are all zero, the bank property excludes any nonzero residual. For b≤3 there is a simpler interpretation: the nonzero raw blocks of a compact residual are consecutive, for a zero block separating two nonzero polynomials would force two disjoint products, each needing at least two contacts. The unlike-endpoint argument also handles noncontiguous runs, so no such restriction enters the general theorem.

## Sources and exact replay

[Shannon's Pascal recovery](https://github.com/eliottcassidy2000/math/commit/cf16dd85bba6cbe3536ea9bb42ac6b1bd3d1744a) uses periodic stride search and a single inverse rail; the companion discrepancy avoids period dependence. [The noisy pin-multicover note](https://github.com/eliottcassidy2000/abstract-structures/blob/e4f71ae1998fafbf5f3071807e8725d9df033f37/abstract-concepts/gilbreath-low-contact-stencil-noisy-pin-multicovers.md) computes the bank slope at two and three contacts by [Karp's minimum-cycle-mean method](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/Archive/ERL-m-77-47.pdf). The [June blue code](https://github.com/eliottcassidy2000/math/blob/fc13beb056250016c9307348a367fbf45060d47f/01-canon/theorems/THM-477-the-blue-code.md) separates paired interior orbits from fixed hypotenuse positions; here the terminal state is an explicit boundary mark and two block boundaries, not symmetry partners, drive the subtraction.

Replay verifies 189,240 contact tapes with up to five contacts, 657,944 single-contact matrix localizations and 104,918 two-contact audits. Audits are represented by a known active raw position; their noisy correctness is handled analytically by majority and cached-bank coverage.

```js
const bit=(u,i)=>(u>>i)&1;
function inv(X,P){
 const Y=Array(X.length).fill(0);
 for(let i=0;i<X.length;i++){let y=X[i];for(const j of P)if(j&&j<=i)y^=Y[i-j];Y[i]=y;}return Y;
}
function run(X,P){
 const n=X.length,r=P.at(-1),truth=inv(X,P),out=[];
 let degreeFast=0,replies=0;
 const read=i=>i<0||i>=n?0:truth[i], state=i=>Array.from({length:r},(_,j)=>read(i-j));
 const local=i=>P.reduce((a,j)=>a^read(i-j),0);
 function jump(a,L){
  for(let i=0;i<L;i++)a=[P.slice(1).reduce((u,j)=>u^a[j-1],0),...a.slice(0,-1)];
  return a;
 }
 function peel(i){
  if(local(i)!==1)throw Error('not a contact');out.push(i);
  const pulse=Array(n).fill(0);pulse[i]=1;
  const Y=inv(pulse,P);for(let j=i;j<n;j++)truth[j]^=Y[j];
 }
 function terminal(){
  while(state(n-1).some(Boolean)){
   let l=-1,h=n-1,a=state(l),b=state(h),neq=(a,b)=>a.some((x,i)=>x!==b[i]);
   while(h-l>1){
    const i=Math.floor((l+h)/2),c=state(i);
    if(neq(jump(a,i-l),c)){h=i;b=c;}else{l=i;a=c;}
   }
   if(!neq(jump(a,1),b))throw Error('matrix telescope');
   peel(h);degreeFast++;
  }
 }
 const on=b=>Array.from({length:r},(_,j)=>read(b*r+j)).some(Boolean);
 terminal();
 while(truth.some(Boolean)){
  const j=Math.floor(truth.indexOf(1)/r),B=Math.ceil(n/r); // one verified positive from the cached bank
  replies++;
  let l=-1,h=j;
  while(h-l>1){const m=Math.floor((l+h)/2);if(on(m))h=m;else l=m;}
  const firstBlock=h;l=j;h=B;
  while(h-l>1){const m=Math.floor((l+h)/2);if(on(m))l=m;else h=m;}
  const lastBlock=l;
  let first=firstBlock*r,last=Math.min(n,(lastBlock+1)*r)-1;
  while(!read(first))first++;while(!read(last))last--;
  if(!(first<last+r))throw Error('coincident endpoints');
  peel(first);peel(last+r);terminal();
 }
 if(X.flatMap((x,i)=>x?[i]:[]).join()!==out.sort((a,b)=>a-b).join())throw Error('recovery');
 if(2*replies+degreeFast!==out.length)throw Error('audit accounting');
 return [degreeFast,replies];
}
let cases=0,matrixRemovals=0,bankAudits=0;
for(let r=1;r<=4;r++)for(let mask=0;mask<2**(r-1);mask++){
 const P=[0];for(let j=1;j<r;j++)if(bit(mask,j-1))P.push(j);P.push(r);
 const n=18,X=Array(n).fill(0);
 function visit(i,k){const [a,b]=run(X,P);matrixRemovals+=a;bankAudits+=b;cases++;if(k<5)for(let j=i;j<n;j++){X[j]^=1;visit(j+1,k+1);X[j]^=1;}}
 visit(0,0);
}
console.log({cases,matrixRemovals,bankAudits});
```
