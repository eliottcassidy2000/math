# One-defect Gilbreath residue model: exact zero-pair involution

Use [Erdős's one-defect normalization](https://github.com/eliottcassidy2000/math/commit/4c889a1de899747e2604ef4f47b2bc7234a10dcd): normalize slope v=0 and write
`K_j=(j−1)/4+x/(2j)`
for the unique zero block of phase j!=0, with all quantities on the right in F_q. The phase 0 vanishes in every block exactly when x=0. This note gives a collision geometry and an O(q²) exact residue replay, replacing a per-seed sort.

Subtracting the two block expressions gives `(j−j')(1/4−x/(2jj'))`. For nonzero x the only distinct phases in a common block are paired by the involution j -> 2x/j. Fixed points are the roots of j²=2x. Consequently there are exactly (q−1+f)/2 occupied blocks at each nonzero seed, with f=0 or 2 according to whether 2x is nonsquare or square. At x=0 the ordinary phases occupy distinct blocks and phase 0 puts an additional zero in every block. Thus *every* bucket contains at most two zeros, and its two extremes are the entire data needed for the longest-gap read. In addition `K_(-j)=−K_j−1/2`, giving an exact reflected block pairing independent of the seed.

Scan the q buckets for each of the q seeds, storing first and last phase in each. Check gaps inside a bucket, between nonempty buckets, and across the period seam. The resulting O(q²) time and O(q) memory keep the address correction; checking only which buckets are empty would lose up to q residues near each endpoint.

Exact cross-check:
```
q       longest zero-free segment    a maximizing seed x
23      221                          2
509     8240                         138
1009    19444                        923
2003    44207                        114
4001    124990                       185
```

Replay for prime q:
```js
function longest(q){
 const inv=new Int32Array(q), lo=new Int32Array(q), hi=new Int32Array(q);
 inv[1]=1;
 for(let j=2;j<q;j++)inv[j]=(q-Math.floor(q/j)*inv[q%j]%q)%q;
 let best=0,seed=-1;
 for(let x=0;x<q;x++){
  lo.fill(q);hi.fill(-1);
  if(x===0){lo.fill(0);hi.fill(0);}
  for(let j=1;j<q;j++){
   const k=((x+j*(j-1)*inv[2])%q)*inv[(2*j)%q]%q;
   lo[k]=Math.min(lo[k],j);hi[k]=Math.max(hi[k],j);
  }
  let first=-1,prev=-1,m=0;
  for(let k=0;k<q;k++)if(hi[k]>=0){
   const a=q*k+lo[k],b=q*k+hi[k];
   if(first<0)first=a;else m=Math.max(m,a-prev-1);
   m=Math.max(m,b-a-1);prev=b;
  }
  m=Math.max(m,first+q*q-prev-1);
  if(m>best){best=m;seed=x;}
 }
 return [best,seed];
}
```

These are exact for the normalized one-minority-sign modular recurrence. None asserts that the seed occurs among consecutive primes or gives a new asymptotic bound on the largest gap.
