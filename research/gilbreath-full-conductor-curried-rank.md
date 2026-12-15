# The marked wheel cut has curried rank 135 and optimal sequential width 45

Input: [full-conductor blind spot](https://github.com/eliottcassidy2000/math/blob/4dd774611c0b89c342007abcd00ab46bfb6f84ab/research/gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md), [named transition ranks](https://github.com/eliottcassidy2000/math/commit/4da992b5686131aa4a1d7244b0f06dda2679c167), [port frames and scores](nine-clock-three-image-score-frame.md). The marked arc is on units modulo 255255 and reads (u−5141 mod 255255)≥127627. Let T be its indicator projected away from all proper CRT marginals, i.e. averaged out along each prime separately and subtracted.

* Every flattening of T across a split of the six primes has its maximal dimension rank **except** {5,7,11} vs {13,17}, with 3 adjoined to either side. This is a 135×165 matrix (up to transpose), of **exact rank 134**. The relation in the 135 row coordinates is primitive, supported on 71 entries, with coefficients of size at most 6. The split {5,7,13} vs {11,17} (put 3 anywhere) has exact rank 135.
* Thus a single collection of fully separated products needs at least **135 terms** to express the exact read modulo all proper-margin information. Allowing interpolation or arbitrary real factors does not change this lower bound. A finite linear sequential read can do better: its smallest possible *largest intermediate dimension* is **45**, if CRT primes can be ordered first. One example is 3,5,13,17,7,11 with successive ranks 1,3,33,45,9. Exactly 96 of the 720 orders attain 45. These are exact linear representation budgets, not bounds on primality, on approximate error, or on the cost of direct marked interval counting. In particular they do not contradict [measuring the original arc directly](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md).

The centered CRT dimensions are p−2 = 1,3,5,9,11,15. Dropping the last residue coordinate per prime is an injective coordinate restriction on zero-sum vectors, with inverse obtained by taking the negative sum; tensor that restriction to preserve all ranks. The modular pivots below give rational lower bounds, and the lifted null relation is checked over the integers for the only nonfull cut. The prime 3 is a one-dimensional factor and has no effect on ranks.

For sequential width, matrix rank at every prefix/suffix cut is necessary and sufficient by iterated rank factorization over Q. Ignore the one-dimensional factor. After the second and third primes the cuts correspond to the two disjoint end pairs. Any pair of rank less than 45 must contain the dimension 3, so two such disjoint pairs are impossible. At width 45 the pair {5,9} must occur and can be paired with either {3,11} or {3,15}. Each gives two orientations and two orders within each pair, times six insertion places of the unit-dimensional prime. All single-end dimensions are at most 15. This is a currying/order effect even though the underlying marked cut is unchanged.

## Exact JS replay
```js
const ps=[3,5,7,11,13,17], W=255255, N=92160, P=65521;
const d=ps.map(p=>p-1), e=ps.map(p=>p-2), a=new Int32Array(N);
for(let u=0;u<W;u++){
 let k=0;
 for(const p of ps){let r=u%p;if(!r){k=-1;break;}k=k*(p-1)+r-1;}
 if(k>=0)a[k]=+((u-5141+W)%W>=127627);
}
let st=N;
for(const b of d){
 st/=b;
 for(let i=0;i<N;i+=st*b)for(let j=0;j<st;j++){
  let s=0;for(let k=0;k<b;k++)s+=a[i+j+k*st];
  for(let k=0;k<b;k++){const m=i+j+k*st;a[m]=b*a[m]-s;}
 }
}
function inv(x){let y=1,k=P-2;while(k){if(k&1)y=y*x%P;x=x*x%P;k>>=1;}return y;}
for(let mask=1;mask<32;mask++){
 const nr=e.reduce((s,t,i)=>mask>>i&1?s*t:s,1), nc=22275/nr;
 const vals=Array.from({length:nr},()=>new Int32Array(nc));
 for(let j=0;j<N;j++){
  let k=j,x=0,y=0,r=1,s=1,ok=true;
  for(let i=5;i>=0;i--){
   const v=k%d[i];k=(k-v)/d[i];
   if(v>=e[i]){ok=false;break;}
   if(mask>>i&1){x+=r*v;r*=e[i];}else{y+=s*v;s*=e[i];}
  }
  if(ok)vals[x][y]=a[j];
 }
 const lift=mask===14||mask===15, n=nc+(lift?nr:0);
 const m=vals.map((r,i)=>Int32Array.from(lift?[...r,...Array.from({length:nr},(_,j)=>+(i===j))]:r,x=>(x%P+P)%P));
 let rank=0;
 for(let j=0;j<nc&&rank<nr;j++){
  let p=rank;while(p<nr&&!m[p][j])p++;if(p===nr)continue;
  [m[rank],m[p]]=[m[p],m[rank]];
  const z=inv(m[rank][j]);
  for(let i=rank+1;i<nr;i++)if(m[i][j]){
   const u=m[i][j]*z%P;
   for(let k=j;k<n;k++)m[i][k]=(m[i][k]-u*m[rank][k]%P+P)%P;
  }
  rank++;
 }
 if(rank!==Math.min(nr,nc)-(lift?1:0))throw Error('rank');
 if(lift){
  const w=m[rank].slice(nc), z=inv(w.find(x=>x));
  const v=Array.from(w,x=>{const t=x*z%P;return t>P/2?t-P:t;});
  if(v.filter(Boolean).length!==71||Math.max(...v.map(Math.abs))!==6)throw Error('profile');
  for(let j=0;j<nc;j++)if(v.reduce((s,x,i)=>s+x*vals[i][j],0))throw Error('exact null');
 }
}
```

## Splitting by reflection does not lower rank

The [even-component counterexample](https://github.com/eliottcassidy2000/math/blob/c6f561c337bef16c409fcb696f9d7f40f8275c48/research/gilbreath-255255-even-full-conductor-cut-obstruction.md) finds that the even part has only about 2.14% of the full-conductor squared norm, but that is not a rank reduction. **Each** of the even and odd parts separately has full possible flattening rank at **all 31** cuts. In particular on the sole exceptional cut the original sum has rank 134 while each parity projection has rank 135: combining the parts creates a cancellation rather than one part inheriting the original rank defect. Each parity alone still needs at least 135 separated products and has optimal order width 45. This does not lower-bound an *approximate* rank, and reflects shape rather than energy.

Replay: after the integer projection loop, replace its array by
`a.map((v,j)=>v+sign*a[N-1-j])`, separately for sign=+1 and −1; reversal of the mixed-radix index sends all unit residues to their negatives. Paste the new array back with `a.set`. In the rank loop set `lift=false` on all cuts and keep the same modular pivot check. The missing factor of 2 is immaterial to rank.

## A conventional prime-count check fails to reach the live window

[The proper mod-15 route veto](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6138214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md) needs excess 37,455,693,767.5 over the 3/8 reference on the specified consecutive-prime block. Let D(x) be the count of primes in {1,2,13} mod 15 through x, minus 3/8 of all unit-primes mod 15 through x. Bennett–Martin–O’Bryant–Rechnitzer [Theorem 1.3, (1.10)–(1.13)](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=5) gives `|D(x)| < (15/4)(1/840)x/log² x` for x≥8·10^9: the main terms cancel and the total absolute weight across eight classes is 15/4. Two endpoints then bound the excess by `y/(112 log² y)` at upper endpoint y, if both ends are above threshold. Half-open intervals use the immediately preceding integers. If the lower end is below threshold use the trivial bound 5·10^9 on its contribution. These certify the veto for y≤5.4·10^15 (monotonicity above threshold and log(5.4·10^15)>36 suffice). This is already far below the [existing unconditional location floor above 3.6·10^34](weil-gilbreath-three-loss-155-span-location-corollary.md). Thus the direct endpoint PNT estimate does not improve the live floor; a genuinely short-interval input, or additional route constraints, is needed. It would be wrong to treat the slab’s “first N labels” as the first N primes globally.
