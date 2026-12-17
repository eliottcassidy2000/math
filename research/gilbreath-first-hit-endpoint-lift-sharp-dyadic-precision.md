# Sharp dyadic precision of a single right-endpoint lift

**Result.** Fix a strictly increasing integer input row of length d+1 and change only its last entry q to a sufficiently large Q. Let z_i be the signed difference (right minus left) at the rightmost gate of the original row i (numbering the first difference row i=1). The entire d-deep triangles agree entrywise modulo 2^k if and only if Q ≡ q mod 2^k and
`k ≤ min_{z_i<0} v_2(2|z_i|)`,
with empty minimum infinite. All cells except the right edge agree as integers. In particular the left edge agrees *exactly* at every depth less than d, not merely modulo the wheel.

**Proof.** The right edge is the nested fold x_0=X, x_i=|x_{i-1}-c_i|, where c_i is the second-to-last entry of the preceding row, independent of X. For Q>sum c_i all its differences have positive sign, and its final value is Q−sum c_i. At each gate, assuming the previous entries congruent, the signed difference of the lifted triangle equals z_i modulo 2^k. An original negative sign changes that output by 2 z_i modulo 2^k; nonnegative signs make no change. Induction proves both directions. More generally an odd wheel W coprime to q can be imposed on the *inputs*, by taking Q ≡ q mod 2^k W. [Dirichlet's theorem](https://kskedlaya.org/ant/chap-primes-in-ap.html) then supplies unbounded prime endpoints. This does not impose consecutivity and does not claim matching derived integer cells modulo W.

**A fixed address with arbitrarily many blind bits.** The genuine initial prime block (2,3,5,7,11) has every signed right-edge gate positive: its right neighbor constants are (7,2,0,1), with sum 10. Replace 11 by any sufficiently large prime Q congruent to 11 modulo 2^k W, for any W not divisible by 11. The entire triangle matches mod 2^k; the entire comparison record, including ties, also matches. Its first failed left-wall test is at depth exactly 4, at height Q−10 rather than 1. For example (2,3,5,7,23) gives height 13 and matches the whole triangle mod 4 as well as the input residues mod 3. This strengthens the orientation-record obstruction in the [dyadic checksum discussion](https://github.com/eliottcassidy2000/math/blob/c06c85186f2c7926a237c253f0d354a98004c7c4/research/ramanujan-gilbreath-dyadic-apex-orientation-checksum.md); keeping the numerical endpoint fixed there is a different restriction.

**Finite check.** For rows formed by the first d+1 actual primes, the sharp caps at d=2,4,8,16,32,64,128,256,512,1024 are respectively ∞,∞,2,2,2,1,2,2,2,2. For every integer d in 2..1024 only d=2,4 permit three or more bits under sufficiently large endpoint lifts. For a literal depth-32 example matching inputs mod 2²·3·5·7·11·13·17·19, replace prime 137 by 77,597,657. Trial division verifies primality; the apex changes from 1 to 77,597,469, and the full triangles agree mod 4. At depth 64 the reversal at the terminal gate has magnitude 1, so this mechanism cannot preserve two bits. The interior first-odd examples near much larger primes are not failures of the anchored conjecture either.

```js
function profile(row) {
  let precision = Infinity, csum = 0, first = 0;
  for (let i=1; row.length>1; ++i) {
    const c = row.at(-2), z = row.at(-1)-c;
    csum += c;
    if (z<0) {
      let x=-2*z, k=0;
      while (x%2===0) { x/=2; ++k; }
      precision=Math.min(precision,k);
    }
    row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
    if (!first && row[0]!==1) first=i;
  }
  return {precision,csum,first,apex:row[0]};
}
function prime(n) {
  if(n<2)return false;
  for(let p=2;p*p<=n;++p)if(n%p===0)return false;
  return true;
}
const primes=[];
for(let n=2;primes.length<1025;++n)if(prime(n))primes.push(n);
const rows=Array.from({length:1023},(_,i)=>profile(primes.slice(0,i+3)));
if(rows.flatMap((r,i)=>r.precision>=3?[i+2]:[]).join()!=="2,4")throw Error();
const x=77597657, a=profile(primes.slice(0,33)), b=profile([...primes.slice(0,32),x]);
if(!prime(x)||(x-137)%19399380||a.apex!==1||b.apex!==77597469||b.first!==32)throw Error();
```

**Research dictionary.** This is a first-crossing certificate in the sense of the marked Collatz wedge: the complete early integer trace is unchanged, not just the eventual state. The nested right-edge fold isolates a one-dimensional chamber like a signed stencil, and the minimum valuation over violated signs gives the local precision bottleneck. To rule this mechanism out for consecutive primes, the missing hypothesis must say something about *unmarked integers inside the final gap*. A wheel retaining only the marked residues cannot do so.
