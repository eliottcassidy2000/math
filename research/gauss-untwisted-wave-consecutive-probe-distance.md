# Exact noisy full-period probe budgets for the untwisted two-track wave

Extend [Cauchy's complete-period placement law](cauchy-reflected-two-track-fixed-probe-observability.md). The two initial tracks are arbitrary on a ring of even width N. Read the current track at each fixed probe site for N ticks. Faults here are wrong or erased **scalar site–tick bits**, not losses of a whole site or an entire time row. Let D=2e+s+1 for e errors and s announced erasures.

For N>=8 even the exact minimum number of sites is

    D=1: 2 adjacent sites
    D=2: 3 consecutive sites
    D=3: 3 sites at 0,1,3
    4<=D<=N: D consecutive sites.

D>N is impossible even reading all sites. For widths 4 and 6, the D=3 case instead needs four sites. At width 36 this gives three sites for one wrong bit, and four consecutive sites for one wrong bit plus one erased bit, reading all 36 ticks at each. This arbitrary-state distance result is separate from finite multiplier recognition or the twisted seam.

## Distance of any consecutive bank of length at least four

Treat a site's time trace as a word u_j in F₂[z]/(z^N+1) where z is a cyclic tick. The wave obeys u_(j+1)=(z+z^(-1))u_j+u_(j−1). Write w_j for the Hamming weight of a site's time trace; the codeword weight is the sum over probed sites. The pure traveling impulse has weight one at every site, giving the universal upper bound of one unit of distance per probe, regardless of placement.

For k consecutive probe sites consider a nonzero state with total weight below k. If all consecutive pair sums are at least two, disjoint pairs settle even k. For odd k the only possible underestimate is total k−1: pairing from either end forces both endpoints zero and every pair sum two, hence weights 0,2,0,2,...,0. But 0,u,0 would give (z+z^(-1))u=0, and a nonzero such word is two-periodic of weight at least N/2, so weight two is impossible for N>=6. Width four only needs the even case.

Otherwise an adjacent pair has weights 0,1 in some order (two zero traces would force the whole state zero). From that zero site the traces are the shifts of Cauchy's step-two sum applied to a singleton: at cyclic distance d in the forward direction their weight is min(d,N−d), because each parity subcycle has length N/2. The k smallest weights of this triangular distance word sum to floor(k²/4)>=k for k>=4. This contradicts the underestimate. Thus consecutive blocks have distance exactly k and in particular also reconstruct the full state.

## The two small distance thresholds

Cauchy's observability law rules out a single site and makes adjacent pairs invertible. Any successful pair therefore gives the whole 2N-bit output space and has distance one. Adding the next site gives distance exactly two: inputs (u0,u1) have third output u0+(z+z^(-1))u1, so an input singleton cannot go undetected in that third output, and putting a singleton in u0 costs two total.

For sites 0,1,3 the third output is S u0+(S²+1)u1 with S=z+z^(-1). At N>=8 the response masks have weights two and three. Neither has a nontrivial translation fixing it: the two-point mask has step two and the three-point mask has support at −2,0,2. A weight-two input on the same trace therefore has a nonzero third output. For one input bit in each trace, the third outputs cannot cancel because their weights differ. Inputs of weight one have total output weight at least three, and an input singleton in u0 attains three. At N=4 all triples are equivalent to three consecutive sites. At N=6 the gap partitions up to reflection are (1,1,4),(1,2,3),(2,2,2). The first has distance two, the second is the 0,1,3 bank where S²+1 is fixed by a shift of two (giving a cancelling two-bit input), and the third is noninjective by the gcd criterion.

## Small exact replay

```js
for(const N of [4,6,8]){
 const mask=(1<<N)-1;
 const S=x=>((x<<1|x>>(N-1))^(x>>1|x<<(N-1)))&mask;
 const states=[];
 for(let a=0;a<=mask;a++)for(let b=0;b<=mask;b++){
  if(!(a|b))continue;
  let u=a,v=b;const w=Array(N).fill(0);
  for(let t=0;t<N;t++){
   for(let j=0;j<N;j++)w[j]+=u>>j&1;
   [u,v]=[v^S(u),u];
  }
  states.push(w);
 }
 const d=Q=>states.reduce((m,w)=>Math.min(m,Q.reduce((x,j)=>x+w[j],0)),Infinity);
 for(let k=4;k<=N;k++)if(d(Array.from({length:k},(_,i)=>i))!==k)throw Error("consecutive");
 let best=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)best=Math.max(best,d([i,j,k]));
 if(best!==(N<8?2:3))throw Error("triples");
}
```
