# The entire denominator law of a marked return

This gives an independent derivation and replay of the [full local denominator law](https://github.com/eliottcassidy2000/abstract-structures/blob/cb8f38ab8c9d7b2f13ff611210f861e40288a140/abstract-concepts/marked-return-full-p-adic-denominator-law.md), extending [Euler's exact zero-defect density](https://github.com/eliottcassidy2000/math/blob/9255fbbd6c0cc890631f93296e3bdf8dadaebebf/research/absolute-shtuka-marked-return-exact-local-density.md). In the ordinary block lattice circuit, let the n marked returns be independent Haar matrices in GL_r(Z_p), with Smith heights 0≤s_1≤…≤s_r. Let K be the least power of p clearing the denominators of their unique rational extension. For h≥0 put
```
c_j=(s_j−h)_+,        k=#{j:c_j>0},
v_ij=(s_j−s_i−h)_+,  f_j=#{i:s_i≥s_j−h},
F=product over j=1..r of (p^f_j−p^(r−j)),
H=sum over i,j of (v_ij−1)_+,
U=product over i=0..k−1 of (p^r−p^i) · p^[r sum_j (c_j−1)_+].
```
Then the exact cumulative law is
```
Pr(K≤p^h) = F / (|GL_r(F_p)| p^H U^(n−1)).
```
Differences of adjacent values give exact masses. Precision max(1,s_r) suffices, and at h=s_r every return has passed. At h=0 this is Euler's flag and independent-column formula. At h>0 the allowed first digits generally form a nested-column pattern, not a flag stabilizer group.

To prove the formula, the block equations for the given marked circuit are X_i A=B_n−B_i and Y A=A B_n. Smith-reduce A. Multiplication by p^h replaces the required comparison-column precisions by c_j, and the individual entry precisions for B_n by v_ij. Mod p, column j is now constrained to the coordinate subspace of dimension f_j spanned by rows with s_i≥s_j−h. Choose columns in descending order j=r,…,1. Their allowed spaces are nested increasingly in this order, so exactly p^(r−j) vectors in the allowed space are forbidden by the already chosen span. This proves the factor F, even when the allowed pattern is not closed under multiplication. The H prescribed higher digits cost p^H independently. Given B_n, each of the other matrices must match an ordered independent k-frame mod p and its prescribed higher digits, costing U independently of the particular B_n. This proves the whole law.

## Separate clearance budgets

The factorization is stronger than a formula for the maximum. Take the denominator exponents of Y and each X_i separately. For arbitrary budgets h_0,h_1,…,h_(n−1), the exact joint CDF is
```
P(Y clears at h_0) · product_i U(h_i)^(-1),
```
with the first factor F(h_0)/(|GL_r(F_p)|p^H(h_0)). This follows by conditioning on B_n: every X_i clearance probability is constant in B_n for every h_i and the other B_i are independent. Thus all n scalar clearance exponents are independent, not just their zero events. The upper-corner clearance can be priced separately from the n−1 overlap repairs. This is an independence statement about the scalar exponents, not the actual transported matrices.

For example, at p=2 with s=(1,3) and n=2, the cumulative values at exponents 0,1,2,3 are 1/576, 1/36, 1/3 and 1. Separate prime laws multiply for independent local reports; that statement does not assume that a family produced by a particular global arithmetic construction has this measure. This is a local integral-return calculation, not a result on source-specific arithmetic Frobenius.

## Replay
The following enumerates 18,471,168 finite return tuples across four example settings and checks each cumulative count against the formula. It counts repeated choices of the other returns by powering an exact per-final-return count.
```js
function lg(p,r){let x=1n;for(let i=0;i<r;i++)x*=p**BigInt(r)-p**BigInt(i);return x;}
function factors(p,S,h){
 const r=S.length,C=S.map(x=>Math.max(0,x-h)),k=C.filter(Boolean).length;
 const c=(a,b)=>Math.max(0,b-a-h);
 let F=1n,H=0,E=0,U=1n;
 for(let j=r-1;j>=0;j--){
  const f=S.filter(x=>x>=S[j]-h).length;
  F*=p**BigInt(f)-p**BigInt(r-1-j);
  H+=S.reduce((z,a)=>z+Math.max(0,c(a,S[j])-1),0);
  E+=Math.max(0,C[j]-1)*r;
 }
 for(let i=0;i<k;i++)U*=p**BigInt(r)-p**BigInt(i);
 return [F,lg(p,r)*p**BigInt(H),U*p**BigInt(E)];
}
function verify(p,S,n){
 const e=Math.max(...S,1),q=p**e,V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++)if((a*d-b*c)%p)V.push([a,b,c,d]);
 const N=BigInt(V.length), res=[];
 for(let h=0;h<=e;h++){
  let actual=0n;
  const stab=[1,p**Math.max(0,S[1]-S[0]-h),1,1];
  const v=S.map(s=>p**Math.max(0,s-h));
  for(const B of V){
   if(!B.every((x,i)=>x%stab[i]===0))continue;
   let count=0n;for(const A of V)if(A.every((x,i)=>(x-B[i])%v[i%2]===0))count++;
   actual+=count**BigInt(n-1);
  }
  const [F,D,U]=factors(BigInt(p),S,h);
  if(actual*D*U**BigInt(n-1)!==F*N**BigInt(n))throw Error([p,S,n,h,actual]);
  res.push([String(actual),String(N**BigInt(n))]);
 }
 return res;
}

for(const row of [[2,[0,2],3],[2,[1,3],2],[3,[0,2],2],[3,[1,1],3]])console.log(row,verify(...row));
```
