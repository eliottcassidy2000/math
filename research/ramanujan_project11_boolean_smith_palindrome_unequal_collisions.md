# Palindromic Smith losses for unequal collisions in Boolean Hasse packets

The [Boolean Ferrers chain formula](https://github.com/eliottcassidy2000/math/blob/7064f10646f5b06382ca9c4ff750d525a5a5d916/research/project11-boolean-ferrers-many-collision-smith.md) computes all elementary divisors at equal spacings and good residue characteristic. A different exact law works for arbitrary axis spacings and *every* prime, even when the integral chains do not split: all Smith exponents occur in complementary pairs, the extremes are explicit, and for a one-upgrade cap this determines the entire list.

Take any axis-collision sector of the same raw two-jet comparison. On axis i the two nonunit slots have block [[δ_i²,0],[2δ_i,δ_i²]] after eliminating the two unit slots by the lower-triangular change from that paper. The change is lower triangular separately on each axis, so it respects the supplied downsets. Choose a nonempty downset F of upgrade subsets for the remaining sector; both input and read sets use F. Write a_i=v(δ_i), B=2 sum a_i, u_i=2/δ_i and c_i=max(0,a_i−v(2)). The sector matrix M equals P Z_u, where P=prod δ_i² has valuation B and
```
Z_u[t,s] = product of u_i over i in t minus s,   if s⊆t;
           0 otherwise.
```
For r=|F| denote the sorted Smith exponents by e_1,...,e_r and put C=max_{t in F} sum_{i in t} c_i. Then
```
e_j+e_(r+1−j) = 2B,
e_1 = B−C,     e_r = B+C.
```
Thus a cap of at most k upgrades pays the sum of the k largest c_i at the extreme, not the k largest a_i when p=2. If all spacings have valuation one at p=2, every exponent in the sector equals B, independent of puncturing. The spectrum depends on the valuations a_i and on F, not on the unit parts of the spacings: changing each u_i by a unit is diagonal conjugacy with diagonal entry the product of those units over a subset, and changing P by a unit has no effect.

**Proof.** Every interval [s,t] of the subset poset with t in F is the full Boolean interval. Its inverse weighted zeta transform is consequently Z_(−u), by the binomial alternating sum: each summand contributes the same product of u_i and opposite signs. With J diagonal, J_tt=(-1)^|t|, this gives P² M^(−1)=J M J. Multiplying the inverse by P² gives exponents 2B−e_r,...,2B−e_1; the right side has the original Smith spectrum. The minimum exponent is the minimum entry valuation. For a given row t, choosing the column s to contain precisely the elements of t where v(u_i)>0 minimizes the valuation; that column is available by the downset property. This gives B−C and hence the largest by symmetry.

**One-upgrade cap.** Only empty and singleton subsets survive, and the sole off-diagonal column is the vector of u_i below the first diagonal entry. Choose the lowest-valuation u_i and subtract its multiples from all other positions in that column; to preserve the diagonal undo the induced changes on the singleton columns. These operations are integral because all ratios u_j/u_i are integral. This leaves a single two-by-two block and independent diagonal slots. Thus if b axes may upgrade at all, the exact list is
```
B−max_i c_i,   B repeated b−1 times,   B+max_i c_i
```
for b>=1 (only B for b=0). For example p=2 and two spacings of valuations 2 and 3 give (8,10,12), even though the good-characteristic equal-spacing chain argument does not apply. These results price only a supplied marked chart and do not construct a common Witt arithmetic frame.

## Replay

```js
console.log((()=>{
const v=(x,p,K)=>{if(x===0n)return K;let c=0;while(x%p===0n){x/=p;c++;}return c;};
const inv=(x,m)=>{let a=x,b=m,u=1n,w=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,w]=[w,u-q*w];}if(a!==1n)throw [x,m,a];return u;};
let count=0;
for(const p of [2n,3n,5n])for(let m=1;m<=5;m++)for(let k=0;k<=m;k++)for(let trial=0;trial<5;trial++){
 const aa=Array.from({length:m},(_,i)=>1+(i*5+trial*(i+1))%4),B=2*aa.reduce((x,y)=>x+y,0),ep=p===2n?1:0;
 const K=3*B+5,P=p**BigInt(K),mod=x=>(x%P+P)%P;const pop=x=>x?1+pop(x&(x-1)):0;
 const S=Array.from({length:1<<m},(_,i)=>i).filter(i=>pop(i)<=k);
 const A=S.map(t=>S.map(s=>{if((s&t)!==s)return 0n;let b=B,c=1n;for(let i=0;i<m;i++)if((t^s)>>i&1){b-=aa[i];c*=2n;}return c*p**BigInt(b);}));
 const E=[];
 for(let i=0;i<S.length;i++){
  let pv=K,r=i,c=i;for(let j=i;j<S.length;j++)for(let q=i;q<S.length;q++){let t=v(A[j][q],p,K);if(t<pv){pv=t;r=j;c=q;}}
  if(pv===K)throw "precision";
  [A[i],A[r]]=[A[r],A[i]];for(const z of A)[z[i],z[c]]=[z[c],z[i]];
  const u=p**BigInt(pv), f=inv(A[i][i]/u,P/u);
  for(let j=i+1;j<S.length;j++){const q=A[j][i]/u*f%(P/u);for(let t=i;t<S.length;t++)A[j][t]=mod(A[j][t]-q*A[i][t]);}
  E.push(pv);
 }
 const z=aa.map(a=>Math.max(0,a-ep)).sort((a,b)=>b-a).slice(0,k).reduce((a,b)=>a+b,0);
 if(E[0]!==B-z||E.at(-1)!==B+z||E.some((e,i)=>e+E[E.length-1-i]!==2*B))throw [p,m,k,E,z];
 if(k===1&&E.slice(1,-1).some(e=>e!==B))throw E;
 count++;
}
return count;})()); // 300
```
