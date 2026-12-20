# All prime counts modulo four still never change the weight-three guess

The [paired mod-four lifts](https://github.com/eliottcassidy2000/math/blob/01ea038b71736624ca2ded6ef9692d73e7ed5cb2/research/gauss-gilbreath-paired-mod-four-invisible-join.md) do not change the optimal guess. In fact even raising **every** prime total to mod 4 does not help for the 1:2 prior. The exact error is **1/3**, and the conditional total variation is still **15156341/8589934592**, exactly what one gets from lifting only 61 and leaving the other prime counts at parity. There is thus no improvement even in equal-prior optimal error, though particular likelihood ratios do change. The largest rare/common conditional likelihood ratio under the full mod-four read is 179180434597495113385 / 178085516046863749379, strictly below 2.

The [exact integer decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/62650dd4c49fc1d342132fab487edea7ba812798/abstract-concepts/gilbreath-fence-exact-bayes-integer-readout.md) does beat the prior, with error about 32.2725%. This mod-four result is not a substitute for the integer decoder.

## Coefficient check

Prime 17's parity identifies weight 10, and all other high contributions except the two weight-three alternatives are fixed or common. Subtract them. By the [exact marginal census](https://github.com/eliottcassidy2000/math/blob/8270d20d8413890f042439f98f9e4de5339a400e/research/hadamard-gilbreath-optimal-fence-complete-prime-edit-law.md), the five weight-two charts change only the seven primes 37,41,47,53,61,67,71. Thus the full mod-four test has 4^7=16,384 characters. Evaluate each weighted cofactor exactly over Gaussian integers at the character's roots of unity. An edge changing p,q gets the product of those two character values. Multiply the chart cofactors, then apply the inverse transform one coordinate at a time. For every report compare P[v−e61] with 2P[v−e71]; none favors 61. With equal priors compare the difference instead, using absolute values to obtain the total variation. The normalizer is the sum 209225404778491938192721182720 for the five weight-two charts.

The input below contains named edges of the five pinned [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) components, with local vertex indices. The same coefficients and estimates hold for the full prime vector since the omitted coordinates are either determined by the revealed high flag or are constant.

```js
function solve(C,R) {
 const names=[37,41,47,53,61,67,71],D=R.length,L=R.reduce((a,b)=>a*b,1);
 let stride=1;const B=R.map(m=>{const k=stride;stride*=m;return k});
 const digits=k=>B.map((b,i)=>Math.floor(k/b)%R[i]);
 const U=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]], Z=()=>[0n,0n];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
 const zero=a=>!a[0]&&!a[1];
 function div(a,b){const n=b[0]**2n+b[1]**2n,x=a[0]*b[0]+a[1]*b[1],y=a[1]*b[0]-a[0]*b[1];if(x%n||y%n)throw Error("nonexact");return[x/n,y/n]}
 function det(A){
  let prev=U[0],sg=1n;
  for(let k=0;k+1<A.length;k++){
   let j=k;while(j<A.length&&zero(A[j][k]))j++;
   if(j===A.length)return Z();
   if(j!==k){sg=-sg;[A[j],A[k]]=[A[k],A[j]];}
   const v=A[k][k];
   for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=div(sub(mul(A[i][j],v),mul(A[i][k],A[k][j])),prev);
   prev=v;
  }
  return A.at(-1).at(-1).map(x=>x*sg)
 }
 const F=C.filter(([w])=>w===2).map(([w,n,E])=>[n,E.map(([u,v,S])=>[u,v,S.map(p=>names.indexOf(p))])]);
 const T=Array.from({length:L},(_,k)=>{
  const d=digits(k);let z=U[0];
  for(const [n,E] of F){
   const A=Array.from({length:n-1},()=>Array.from({length:n-1},Z));
   for(const [u,v,S] of E){const w=U[S.reduce((j,i)=>j+d[i]*(4/R[i]),0)%4];
    if(u<n-1)A[u][u]=add(A[u][u],w);if(v<n-1)A[v][v]=add(A[v][v],w);
    if(u<n-1&&v<n-1){A[u][v]=sub(A[u][v],w);A[v][u]=sub(A[v][u],w);}
   }
   z=mul(z,det(A));if(zero(z))break;
  }
  return z
 });
 const total=T[0][0];
 for(let i=0;i<D;i++){
  const b=B[i],r=R[i],jump=b*r;
  for(let k=0;k<L;k+=jump)for(let j=0;j<b;j++){
   const v=Array.from({length:r},(_,h)=>T[k+j+h*b]);
   for(let x=0;x<r;x++)T[k+j+x*b]=v.reduce((u,w,h)=>add(u,mul(w,U[((-x*h*(4/r))%4+4)%4])),Z());
  }
 }
 const P=T.map(([a,b])=>{if(b||a<0n||a%BigInt(L))throw Error("inverse");return a/BigInt(L)});
 if(P.reduce((a,b)=>a+b,0n)!==total)throw Error("normalizer");
 const pre=(k,i)=>k+(digits(k)[i]===0?(R[i]-1)*B[i]:-B[i]);
 let risk=0n,tv=0n,better=0,max=[0n,1n];
 for(let k=0;k<L;k++){const a=P[pre(k,4)],b=P[pre(k,6)];
  risk+=a<2n*b?a:2n*b;tv+=a>b?a-b:b-a;if(a>2n*b)better++;
  if(b&&a*max[1]>b*max[0])max=[a,b];
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function rat(a,b){const g=gcd(a,b);return [String(a/g),String(b/g)]}
 return {R,total:String(total),risk:rat(risk,3n*total),TV:rat(tv,2n*total),better,max:rat(...max)};
}
const charts=[[2,10,[[0,1,[47,71]],[0,2,[47,67]],[1,3,[47,67]],[2,3,[67,71]],[3,4,[37,71]],[3,5,[37,47]],[6,9,[47,71]],[6,4,[47,61]],[9,7,[47,61]],[4,7,[61,71]],[4,8,[37,47]],[8,5,[47,71]]]],[2,18,[[0,1,[53,67]],[0,2,[53,71]],[0,3,[47,53]],[0,4,[47,67]],[0,5,[47,71]],[1,6,[53,71]],[1,7,[47,67]],[1,8,[47,53]],[1,9,[47,71]],[2,6,[67,71]],[2,10,[47,71]],[2,11,[47,67]],[2,12,[47,53]],[6,14,[47,67]],[6,15,[47,71]],[6,16,[47,53]],[3,7,[53,67]],[3,10,[53,71]],[3,8,[47,67]],[3,12,[47,71]],[7,14,[53,71]],[7,4,[47,53]],[7,17,[47,71]],[10,14,[67,71]],[10,15,[47,67]],[10,5,[47,53]],[14,11,[47,71]],[14,13,[47,53]],[8,4,[53,67]],[8,15,[53,71]],[8,16,[47,71]],[4,11,[53,71]],[4,13,[47,71]],[11,15,[67,71]],[11,17,[47,53]],[15,9,[47,53]],[12,16,[67,71]],[12,5,[53,71]],[12,17,[53,67]],[16,13,[53,67]],[16,9,[53,71]],[5,13,[67,71]],[5,9,[53,67]],[13,17,[53,71]],[17,9,[67,71]]]],[2,24,[[0,1,[61,71]],[0,2,[53,61]],[0,3,[53,71]],[0,4,[41,71]],[0,5,[41,53]],[0,6,[41,61]],[1,7,[53,71]],[1,8,[53,61]],[1,9,[41,61]],[1,10,[41,53]],[1,11,[41,71]],[2,7,[61,71]],[2,8,[53,71]],[2,12,[41,71]],[2,13,[41,61]],[2,14,[41,53]],[7,3,[53,61]],[7,18,[41,61]],[7,19,[41,71]],[7,20,[41,53]],[8,3,[61,71]],[8,21,[41,53]],[8,22,[41,61]],[8,23,[41,71]],[3,15,[41,53]],[3,16,[41,71]],[3,17,[41,61]],[4,9,[61,71]],[4,12,[53,61]],[4,15,[53,71]],[4,16,[41,53]],[4,11,[41,61]],[9,18,[53,71]],[9,21,[53,61]],[9,22,[41,53]],[9,6,[41,71]],[12,18,[61,71]],[12,21,[53,71]],[12,19,[41,61]],[12,23,[41,53]],[18,15,[53,61]],[18,13,[41,71]],[18,17,[41,53]],[21,15,[61,71]],[21,10,[41,61]],[21,14,[41,71]],[15,5,[41,71]],[15,20,[41,61]],[19,13,[61,71]],[19,16,[53,61]],[19,10,[53,71]],[19,11,[41,53]],[13,22,[53,71]],[13,5,[53,61]],[13,6,[41,53]],[16,22,[61,71]],[16,5,[53,71]],[16,23,[41,61]],[22,10,[53,61]],[22,17,[41,71]],[5,10,[61,71]],[5,14,[41,61]],[10,20,[41,71]],[11,6,[61,71]],[11,23,[53,61]],[11,20,[53,71]],[6,17,[53,71]],[6,14,[53,61]],[23,17,[61,71]],[23,14,[53,71]],[17,20,[53,61]],[14,20,[61,71]]]],[2,4,[[0,1,[61,71]],[0,2,[61,67]],[1,3,[67,71]],[3,2,[61,71]]]],[2,3,[[0,1,[61,71]],[1,2,[67,71]]]]];
for(const R of [[2,2,2,2,4,2,4],[4,4,4,4,4,4,4]]){
 const a=solve(charts,R);
 if(a.risk.join("/")!=="1/3"||a.TV.join("/")!=="15156341/8589934592"||a.better)throw Error("wrong decoder");
 console.log(a);
}
```

This is a conclusion about the finite CRT repair readout, not about consecutive primes.
