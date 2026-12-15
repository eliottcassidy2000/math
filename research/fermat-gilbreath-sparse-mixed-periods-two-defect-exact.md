# Sparse mixed periodic signs: exact replay with two minority signs

This extends [the one-defect collision buckets](https://github.com/eliottcassidy2000/math/commit/026f46f8c38a79e14340d3296ab8a417903df797) and complements the [all-template phase automaton](https://github.com/eliottcassidy2000/math/commit/70a603b1a96c3430e8f50e679c3c124e20a08586). It concerns the normalized nonzero-flat first-fold recurrence with a sign period of length q, for odd prime q. For exactly a fixed positive number a of minority signs, global sign reversal lets the minority be minus. Take a<q/2 so drift C=q−2a is nonzero modulo q.

Rotate any minority sign to phase zero, leaving O(q^(a−1)) representative templates. At exactly two minority signs we need only separations d=1 through (q−1)/2: exchanging the two distinguished signs by rotating identifies d and q−d.

For a given sign template start the recurrence at residue x and first increment v. Its q-step phase-zero displacement B does not depend on v, because qv=0. Its displacement at phase j is B+Cj, since a q-step repeat changes the increment by C. Rotate by s=−B/C to make the exceptional phase zero. At this new origin, shifting time by entire q-blocks keeps x and changes v by C, so set v=0 without changing the longest cyclic gap. There are exactly q seeds x to test.

At each nonzero phase j the unique zero block is `K_j=−(x+D_j)/(Cj)`, with D_j the base trajectory for x=v=0. Scan j in increasing order and place the zeros in q buckets indexed by K_j, remembering first/last phase and largest internal gap, then scan inter-bucket gaps and the period seam. Add phase zero in every bucket if x=0. This takes O(q²) time for each normalized sign template, O(q^{a+1}) in total for fixed a, and O(q) memory. No bound on the number of zeros in a bucket is needed, because phase-order insertion already sorts all zeros within it.

## Exact two-minority ceilings

The columns d and s refer to the template with minuses initially at 0 and d. The exceptional phase normalization rotates to s. The last column lists consecutive zero positions in that normalized period; a position beyond q² wraps around. All displayed counts are input residues, two more than the first-fold sign count.

|q|Longest segment|d|s|x|Bounding zero positions|
|---:|---:|---:|---:|---:|---|
|5|18|2|2|2|18, 37|
|7|30|1|5|6|2, 33|
|11|82|4|3|1|63, 146|
|13|89|2|2|12|59, 149|
|17|129|2|2|11|258, 388|
|19|224|9|15|17|201, 426|
|23|213|2|2|6|353, 567|
|29|294|2|2|5|795, 1090|
|31|297|15|24|17|688, 986|
|43|469|1|23|28|453, 923|
|101|2077|45|74|85|5324, 7402|
|257|7988|27|143|236|37254, 45243|
|521|15555|228|115|482|26087, 41643|

Direct exhaustive recurrence over both seeds x,v and unnormalized representative templates independently confirms q=5 through 23. At q=23 the two-defect ceiling is 213, below the one-defect 221, so the maximum with *exactly* a minority signs need not grow when a grows. This is a residue comparison; no prime realizations are claimed.

```js
function sparse(q,r){
 const mod=(x)=>((x%q)+q)%q;
 const inv=new Int32Array(q);inv[1]=1;for(let j=2;j<q;j++)inv[j]=(q-Math.floor(q/j)*inv[q%j]%q)%q;
 const lo=new Int32Array(q),hi=new Int32Array(q),d0=new Int32Array(q),u=new Int32Array(q);
 let best=-1,arg;
 if(r===2)for(let d=1;d<=(q-1)/2;d++){tryPattern(d);}
 else tryPattern(0);
 function tryPattern(d){
 const sigma=i=>i===0||(r===2&&i===d)?-1:1;
 const C=mod(q-2*r); if(C===0)return;
 let B=0;for(let i=0;i<q-1;i++)B=mod(B+(q-1-i)*sigma(i));
 const s=mod(-B*inv[C]);
 let a=0,v=0;
 for(let j=0;j<q;j++){d0[j]=a; if(j)u[j]=inv[mod(C*j)];a=mod(a+v);v=mod(v+sigma((j+s)%q));}
 if(a!==0||v!==C)throw Error("normalization");
 for(let x=0;x<q;x++){
  lo.fill(q);hi.fill(-1);if(!x){lo.fill(0);hi.fill(0);}
  let m=0, coords;
  for(let j=1;j<q;j++){
   const k=mod(-((x+d0[j])*u[j]));
   if(hi[k]<0)lo[k]=j;
   else if(j-hi[k]-1>m){m=j-hi[k]-1;coords=[q*k+hi[k],q*k+j];}
   hi[k]=j;
  }
  let first=-1,prev=-1;
  for(let k=0;k<q;k++)if(hi[k]>=0){
   const a=q*k+lo[k],b=q*k+hi[k];
   if(first<0)first=a;
   else if(a-prev-1>m){m=a-prev-1;coords=[prev,a];}
   prev=b;
  }
  if(first+q*q-prev-1>m){m=first+q*q-prev-1;coords=[prev,first+q*q];}
  if(m>best){best=m;arg={d,s,x,C,coords};}
 }
 }
 return {q,r,best,arg};
}
console.log([5,7,11,13,17,19,23,29,31,43,101,257,521].map(q=>sparse(q,2)));
```
