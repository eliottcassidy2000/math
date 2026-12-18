# What switch signs can change in a fixed-prime circle tournament

Freeze the read prime and all antipodal labels in the [circle construction](https://github.com/eliottcassidy2000/math/blob/477e1eb57638f35574ce18e482648007daa113f2/research/heraclitus-fixed-prime-farey-circle-switching-and-frame-orbits.md). Let m be the number of labels, S the original skew sign matrix, and H(d) the number of directed Hamilton paths after switching by d∈{±1}^m. This conditions on one switching class, not the [even-forest average over varying primes](https://github.com/eliottcassidy2000/math/blob/232cce2f5bade9711561c6b04a359ae84cda7db4/research/chord-prime-hamilton-fourier-even-forests.md).

**Uniform mean:** E H = m!/2^(m−1) in every switching class, even if the class has wildly unequal counts. A named ordered Hamilton path requires d_i d_j=S_ij on each of its m−1 edges, and these constraints on a tree determine all signs up to simultaneous reversal. Thus the probability is exactly 2^(1−m).

**Bounded independence:** The multilinear Walsh degree of H(d) is at most 2 floor(m/3). Thus just 2 floor(m/3)-wise independent fair switching signs give exactly the same mean. This bound is sharp for some tournament at every m≥3, and is already sharp on all tested fixed circle primes q=7,11,19,23.

Proof of the degree: expand the path indicator ∏(1+S_ij d_i d_j)/2 along a path. Selected edges form a linear forest. Reversing any odd-length component in the full sum cancels its contribution, since it preserves all endpoint-sign factors but negates the edge-sign product. Each surviving even-length component has at least three vertices and contributes just the two endpoint signs. Hence at most floor(m/3) components appear in one monomial. To see universal sharpness, take r=floor(m/3) disjoint two-edge paths. The coefficient of the Walsh monomial on their 2r endpoints, as a function of the independent edge signs of the original board, contains their forest monomial with nonzero coefficient: its two orientations per component agree, as do all orders of the collapsed blocks. Distinct forests have distinct monomials in the original edge signs and cannot make that coefficient vanish identically. For a board with a nonzero coefficient on U of size 2r, conditioning fair independent signs on the parity product over U gives (2r−1)-wise independence but changes the mean by that coefficient, proving necessity at the universal threshold.

## Fixed-prime exact census

These are counts over the 2^(m−1) distinct labelled cut switches of the norm-one circle's chosen antipodal representatives.

| Read prime q | m | distinct H | minimum | maximum | Walsh degree | number of nonzero Walsh terms of each positive even degree |
|---:|---:|---:|---:|---:|---:|:---|
|7|4|2|1|5|2|4|
|11|6|3|9|29|4|6, 9|
|19|10|34|1855|15465|6|40, 190, 150|
|23|12|102|63109|530493|8|60, 468, 856, 417|

At q=23 in lexicographic representative order, the 8-sign set given by bitmask 383 has coefficient 15. Thus using an otherwise uniform switch law that fixes the product on those eight labels to +1 changes the mean from 233887.5 to 233902.5, although all marginals on up to seven labels remain fair and independent. This is an exact mark-loss witness with 23 fixed, not a statement about the prime-average CLT, the unrestricted Chan–Pak spectrum, or the frequency of reaching any target.

```js
function check(q){
 const R=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q)),V=[],seen=new Set();
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)if((x*x+y*y)%q===1&&!seen.has(q*x+y)){
  V.push([x,y]);seen.add(((q-x)%q)*q+(q-y)%q);
 }
 const m=V.length,N=1<<m,all=N-1;
 const S=V.map(([x,y])=>V.reduce((v,[z,t],j)=>R.has(((x*t-y*z)%q+q)%q)?v|(1<<j):v,0));
 const dp=new Float64Array(N*m),F=new Float64Array(N),H=new Set;
 for(let s=0;s<N;s+=2){
  const A=S.map((v,i)=>(v^(s>>i&1?s^all:s))&~(1<<i));dp.fill(0);
  for(let i=0;i<m;i++)dp[(1<<i)*m+i]=1;
  for(let M=1;M<N;M++)for(let J=M;J;J&=J-1){
   const j=31-Math.clz32(J&-J),z=dp[M*m+j];if(!z)continue;
   for(let L=A[j]&~M;L;L&=L-1){
    const v=L&-L,i=31-Math.clz32(v);dp[(M|v)*m+i]+=z;
   }
  }
  for(let j=0;j<m;j++)F[s]+=dp[all*m+j];F[s^all]=F[s];H.add(F[s]);
 }
 for(let d=1;d<N;d*=2)for(let s=0;s<N;s+=2*d)for(let k=0;k<d;k++){
  const a=F[s+k],b=F[s+k+d];F[s+k]=a+b;F[s+k+d]=a-b;
 }
 const c=Array(m+1).fill(0);for(let s=1;s<N;s++)if(F[s])c[s.toString(2).replace(/0/g,"").length]++;
 if(q===23&&F[383]/N!==15)throw Error("correlation witness");
 return [H.size,Math.min(...H),Math.max(...H),c.filter(Boolean)].join();
}
if([7,11,19,23].map(check).join(";")!=="2,1,5,4;3,9,29,6,9;34,1855,15465,40,190,150;102,63109,530493,60,468,856,417")throw Error("census");
```
