# The critical height coupling has an exact truncation tail

The [conditioned height calculation](gauss_polarized_conditioned_height_and_mixed_packet_laws_20261211.md) and Euler's horizontal critical-depth model reduce the problem to one Haar symmetric r-by-r matrix S over Z_p. The superlattice Γ=(S^(-1) Z_p^r)∩Z[1/p]^r is truncated at p^(−a)Z^r in depth a. The true coupling error is the tail of the **largest** Smith exponent, not the tail of their sum. Both tails have exact finite-state recurrences, with an exponential bound uniform in p. In horizontal rank two the exact failure probability is p^(−a−1).

## A Schur-complement chain

Write P_(r,k) for the probability that a uniform symmetric r-by-r matrix mod p has nullity k. Let σ_j be the nonsingular probability in dimension j, with σ_0=1. Choosing the radical then a nonsingular form on the quotient gives
```
P_(r,k) = [r choose k]_p · p^(−k(2r−k+1)/2) · σ_(r−k).
```
For completeness σ_j=∏_(i≤j, i odd)(1−p^(−i)). Bordering a symmetric matrix by one row and column yields the recurrence σ_(j+1)=(1−1/p)σ_j+p^(−1)(1−p^(−j))σ_(j−1): a nonsingular j-block gives one forbidden value of the new diagonal; a block with one-dimensional radical needs a nonzero pairing with that radical; larger radicals cannot be repaired by a single row. Insert the nullity-one count above to obtain the recurrence and verify the product.

Conditional on the reduction of S having radical dimension k, a congruence change of basis splits a unimodular (r−k)-block in the leading corner. The exact Schur complement on the radical block is p times a fresh Haar symmetric k-by-k matrix. Indeed the leading and off-diagonal blocks merely translate the remaining symmetric block after one divides by p. Row and column elimination preserve the Smith profile, so the old matrix has r−k zero exponents and the remaining exponents are those of the new matrix increased by one. The argument works at p=2 and does not diagonalize a symmetric form into one-dimensional summands.

Let T_r(N)=P(v_p(det S)≥N), and U_r(N)=P(largest Smith exponent ≥N). Set both to 1 for N≤0, and to zero for rank zero and N>0. For N>0:
```
T_r(N) = Σ_(k≥1) P_(r,k) T_k(N−k),
U_r(N) = Σ_(k≥1) P_(r,k) U_k(N−1).
```
Thus computing the truncation error needs only the finite nullity chain. Specifically Γ_a=Γ∩p^(−a)Z^r coincides with Γ iff the largest exponent is at most a, so the failure probability is U_r(a+1).

## Sharp bound and leading determinant tail

Set c_r=1+p^(−1)+...+p^(−r+1). An elementary kernel count gives
```
Σ_k P_(r,k) (p^k−1) = (p^r−1)p^(−r).
```
For each nonzero vector mod p, the equation Sx=0 is r independent linear constraints (carry x to the first coordinate); count the nonzero kernel vectors in expectation. Thus Σ_(k≥1)P_(r,k)p^k c_k=c_r. Induction in N using the determinant recurrence gives T_r(N)≤c_r p^(−N) for every N≥0. As N→∞, T_r(N)~c_r p^(−N). To see this, the normalized sequence p^N T_r(N) has the stated limit at r=1, and for r≥2 its self-term at N−r has coefficient p^(−r(r−1)/2)<1, with all other terms converging by induction in rank. Each of the r residue subsequences is then a contracting recurrence with limit c_r.

In particular U_r(a+1)≤c_r p^(−a−1)≤2p^(−a−1), improving the single-principal-minor truncation estimate. In r=2, P_(2,1)=p^(−1)−p^(−3) and P_(2,2)=p^(−3). Together with U_1(N)=p^(−N), the largest-exponent recurrence gives U_2(N)=p^(−N) exactly. The determinant tail is genuinely larger: at p=2,N=2 it is 20/64, whereas the truncation tail is 16/64. These are errors for coupling whole rational superlattices; specific short-vector events can agree even when the coupling fails. The result concerns the horizontal conditioned toy model, not an unconditioned real height law.

## Exact replay

The code enumerates all symmetric matrices in ten small parameter sets, computes their Smith exponents by modular row/column elimination, and compares with the two recurrences using exact integer counts.

```js
console.log((function(){
const dims=r=>r*(r+1)/2;
const pow=(p,k)=>BigInt(p)**BigInt(k);
const mod=(x,q)=>(x%q+q)%q;
const val=(x,p,k)=>{let a=0;while(a<k&&x%p===0){x/=p;a++;}return a;};
const profiles=(S,p,n)=>{
 const q=p**n,ans=[];let M=S.map(R=>R.slice());
 while(M.length){
  let v=n,ii=0,jj=0;
  for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++){
    const k=val(M[i][j],p,n);if(k<v){v=k;ii=i;jj=j;}
  }
  ans.push(v);
  if(v===n){while(ans.length<S.length)ans.push(n);break;}
  [M[0],M[ii]]=[M[ii],M[0]];
  for(const row of M)[row[0],row[jj]]=[row[jj],row[0]];
  const z=p**v,u=M[0][0]/z;let inv=1;
  while(mod(inv*u,q)!==1)inv++;
  M=M.slice(1).map(row=>row.slice(1).map((w,j)=>mod(w-(row[0]/z)*inv*M[0][j+1],q)));
 }
 return ans;
};
function all(p,r,n,callback){
 const q=p**n,coords=[];
 for(let i=0;i<r;i++)for(let j=i;j<r;j++)coords.push([i,j]);
 const M=Array.from({length:r},()=>Array(r).fill(0));
 for(let z=0;z<q**coords.length;z++){
  let t=z;for(const[i,j]of coords){M[i][j]=M[j][i]=t%q;t=Math.floor(t/q);}
  callback(profiles(M,p,n));
 }
}
const memo=new Map();
function nullities(p,r){
 const id=[p,r].join(),A=Array(r+1).fill(0n);
 if(memo.has(id))return memo.get(id);
 all(p,r,1,u=>A[u.reduce((s,x)=>s+x,0)]++);
 memo.set(id,A);return A;
}
function recursion(p,r,n,type){
 if(n<=0)return 1n;if(r===0)return 0n;
 return nullities(p,r).reduce((sum,b,k)=>{
  if(k===0)return sum;
  const m=Math.max(0,n-(type==="det"?k:1));
  return sum+b*pow(p,(n-1)*dims(r)-m*dims(k))*recursion(p,k,m,type);
 },0n);
}
const cases=[];
for(const [p,r,n] of [[2,2,1],[2,2,2],[2,2,3],[2,2,4],[2,3,1],[2,3,2],[2,3,3],[3,2,3],[3,3,1],[3,3,2]]){
 let det=0n,max=0n;all(p,r,n,E=>{det+=+(E.reduce((a,b)=>a+b,0)>=n)?1n:0n;max+=+(E[r-1]>=n)?1n:0n;});
 if(det!==recursion(p,r,n,"det")||max!==recursion(p,r,n,"max"))throw Error([p,r,n]);
 cases.push([p,r,n,String(det),String(max)]);
}
return cases;
})());
```
