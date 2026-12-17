# Three raw parity marks resolve the deficient inverse reserve at 100,853

[Littlewood](https://github.com/eliottcassidy2000/math/blob/db51cd5b8bac18d8b2385eb51928a42b1678b0c5/research/littlewood-gilbreath-reserve-exact-deficient-seed-count.md) certifies 71 consecutive appends from 99,991 for full-gap cap 80. At the next step its binary relaxation has 162 sites left, reserve 33, and a required reserve of 39. The rarity of deficient seeds is not a prime theorem. This note instead **eliminates all of them with three genuine prime parity reads**, certifying the 72nd append without computing its integer wall.

## Condition the same exact decoder

Take A=9420 relative to the initial binary suffix and k=71. Aggregate the particular inverse into 128 periodic correction costs as in the [dyadic decoder](https://github.com/eliottcassidy2000/math/blob/194e2e22713bef24f6596db4ba64dde66b5190ec/research/gilbreath-pascal-reserve-dyadic-cost-decoder.md). A raw site i known to have bit y pins the correction bit in lane i mod 128 to y XOR z_i. Give the other choice cost L+1 in that lane; because all original costs sum to at most L and the actual seed is consistent, the forbidden assignment cannot minimize. The resulting minimum is exact among parity-consistent words subject to those pins.

On the actual prime trace, **sites 2, 26, and 66** relative to the surviving strip are all one. Their true row depths are 9,501, 9,525, and 9,565 after restoring the initial suffix offset 8, the moving seam 9,420, and the shift 71. Evaluate each by ordinary Lucas parity: at depth j, XOR the half-gaps at lags i whose binary digits are a subset of j. This needs only the old prime residues mod 4, through 100,853; the stencil sizes are 128,128,256. The preceding certificate already made this strip binary, so parity identifies each marked value without replaying its integer absolute differences. These three pins raise the exact minimum to 39. The upper cap 80 could allow a half-gap as large as 40, so the exact 39 ones suffice. The next true prime is 100,907 (gap 54, within the cap).

**Optimality for raw sites and this data.** The best one actual-site pin raises the minimum to 36. The best pair raises it to 38, attained at lanes 26 and 90. Exhausting 128 singles and 8,128 distinct lane pairs proves no two raw sites suffice. Repeated lane marks are equivalent after subtracting the particular word, so checking the first representative of each lane covers all 162 sites. These lower bounds do not apply to arbitrary XOR queries or to a stronger arithmetic relaxation. This is a retrospective local certificate and not a forward bound on future gaps.

## Replay

The following calls the same edge and greedy-cut construction as the source dyadic decoder; the remainder independently uses parity only to read the actual sites. Verify that the prime at index m+1 is 100,907.
```js
// L=162, k=71, P=128. a is the 162-site marked old tail,
// p is the prime list through the next prime, m=p.indexOf(100853).
function check(a,p,m) {
  let L=162,k=71,P=128,z=Uint8Array.from({length:L},(_,i)=>i<k?0:a[i]);
  for(let i=P;i<L;i++)z[i]^=z[i-P];
  for(let s=1,r=P-k;r;r>>=1,s*=2)if(r&1)
    for(let i=L-1;i>=s;i--)z[i]^=z[i-s];
  let w=Array.from({length:P},()=>[0,0]);
  for(let i=0;i<L;i++)w[i%P][z[i]^1]++;
  function trace(j) {
    let v=0;
    for(let i=j;;i=(i-1)&j){
      v^=((p[m-i]-p[m-i-1])/2)&1;
      if(!i)return v;
    }
  }
  let y=Array.from({length:P},(_,i)=>trace(9499+i));
  function dec(w,r){
    let n=w.length/2;
    if(!r)return w.reduce((a,[b,c])=>a+Math.min(b,c),0);
    if(r===w.length)return w.reduce((a,[b])=>a+b,0);
    return dec(w.slice(0,n).map(([a,b],i)=>{
      const [c,d]=w[n+i];
      return r<=n?[Math.min(a+c,b+d),Math.min(a+d,b+c)]:[a+c,b+d];
    }),r<=n?r:r-n);
  }
  function reserve(J){
    let v=w.map(x=>x.slice());
    for(let i of J)v[i][y[i]^z[i]^1]+=L+1;
    return dec(v,P-k);
  }
  let one=0,two=0;
  for(let i=0;i<P;i++){
    one=Math.max(one,reserve([i]));
    for(let j=i+1;j<P;j++)two=Math.max(two,reserve([i,j]));
  }
  return [reserve([]), one, two, reserve([2,26,66]),p[m+1]];
  // [33,36,38,39,100907]
}
```
