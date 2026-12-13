# A203069: exact exclusion of two cost-free spares above the first carry through 2^24 rows

This tests the *literal unordered prime-sum pair* price in the exact-rank problem. Label rows 1,...,q and XOR their internal addresses 0,...,q−1. Keep the first carry word 1. Test whether rank three can be attained with that being the only carry word and with no additional prime-sum pairs.

For any odd XOR word d, the full set of sums is d+2+2z as z runs through the submasks of (q−1) XOR d. Indeed x+(x XOR d)=d+2(x AND NOT d), and x is otherwise freely selectable. Put e=d XOR 1 in S exactly when d is not a prefix 2^j−1 and every listed sum is composite. The two spare directions exist if and only if e,f,e XOR f are all in S: any rank-three kernel containing 1 has a unique two-dimensional even subspace. This parametrizes every possible padding, not merely disjoint tails, and does not assume anything about the arithmetic greedy successor order.

For n=6,...,24, the exact counts of S are 1, 4, 4, 14, 14, 22, 29, 54, 81, 104, 166, 230, 337, 465, 635, 910, 1155, 1561, 2096. No list contains a three-term XOR line. At n=24 there are 2096 safe directions but still no two-dimensional safe plane. This does not exclude a future width or solve the asymptotic exact-rank problem. The 64-row seam optimum remains 224.

Reproduce with Node:
```js
for (let n=6; n<=24; n++) {
  const q=1<<n, p=new Uint8Array(2*q);
  p.fill(1,2);
  for(let a=2; a*a<2*q; a++) if(p[a])
    for(let j=a*a; j<2*q; j+=a) p[j]=0;
  const S=[], safe=new Uint8Array(q);
  for(let d=3;d<q;d+=2) {
    if ((d&(d+1))===0) continue;
    const c=(q-1)^d;
    let z=c;
    while(z && !p[d+2+2*z]) z=(z-1)&c;
    if(!p[d+2+2*z]) S.push(d^1), safe[d^1]=1;
  }
  let line=false;
  for(let i=0;i<S.length;i++) for(let j=0;j<i;j++)
    if(safe[S[i]^S[j]]) line=true;
  console.log(n,S.length,line);
}
```
