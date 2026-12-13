# Exact first-cap survival depth, after imposing Lucas

This sharpens the [two-gap wheel and maximum-height test](https://github.com/eliottcassidy2000/math/blob/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3/research/gauss_gilbreath_maximum_cap_and_two_prime_gap_automaton_20261213.md) by combining them *before* maximizing depth. [Riemann's d=2 case](https://github.com/eliottcassidy2000/abstract-structures/blob/112e648ff251edacb5aeaf3bdafa3aa157d16287/abstract-concepts/four-zero-grid-pythagorean-curvature-and-prime-wheel.md) exhibits the first dyadic cutoff. We get the exact wheel optimum for every normalized gap cap H≥2. Depth m means m+1 gaps in the top window.

* If H=0 mod 3, maximal height H survives in the residue model only through depth zero. The forced {0,H} word cannot contain two gaps above 3 (raw steps 2 and 2(H+1) are the same nonzero residue).
* If H=1 mod 3, maximal height H survives only through depth one. The forced word alternates, so its first difference is constant and its second difference is zero.
* If H=2 mod 3, put a=2, b=2(H+1), and choose any odd prime q≥5 not dividing b. Write t=a/b mod q in [1,q−1]. The exact maximum surviving depth for the wheel mod 3q is
```
m_* = q−3                                               if t=1;
m_* = min(2q−2−t, 2^(1+floor(log2(q−2)))−1)            if t≥2.
```
For actual consecutive primes >q it is an upper bound. In particular the full window cap drops after m_*+1 differences. The bound for H=2 is 3 rather than the seven-gap cutoff of the unrestricted wheel word.

Proof: in the last case at most one raw a can occur. At positive depth a word with no a is constant and dies. Put the unique a at zero-based index j, so the preceding and following b runs have j and m−j edges. The apex is H iff j is a bit-submask of m: the clean all-H reference is zero at positive depth and switching its j-th zero exactly reads the oddness of binom(m,j).

Just before the switch let y be the position in units of b mod q and let z=y+t mod q. On the no-wrap branch 1≤y≤q−1−t, so j≤y−1 and m−j≤q−y−t−1 are simultaneously feasible exactly for m≤q−t−2. On the wrap branch y≥q+1−t and z≥1, so eliminating y gives
```
t≥2,  m≤2q−2−t,  j≤q−2,  m−j≤q−2.
```
The mod-3 starting state is chosen independently to allow the switch. Finally j being a submask says j and m−j partition the bits of m without a carry. Both can be ≤q−2 iff the highest set bit of m is ≤q−2: assign that bit to one side and the smaller remaining integer to the other. Hence the exact dyadic limit. When t≥2 its wrap optimum is at least q−2, so the no-wrap branch cannot improve it. When t=1 the wrap branch is unavailable, and j=0 achieves the no-wrap maximum.

The replay below compares the formula against literal residue walks for H=2,5,…,299. The logical advance is the distinction between a long two-valued block and a long two-valued block capable of carrying the maximum to this apex. The same Lucas screening cannot be moved to lower-level strips without the appropriate cap hypothesis.

```js
for (let H=2; H<=300; H+=3) {
  const a=2, b=2*(H+1);
  const prime=q=>{for(let d=2;d*d<=q;d++)if(q%d===0)return false;return true;};
  let q=5; while(!prime(q)||b%q===0) q++;
  let t=1; while((t*b-a)%q!==0) t++;
  let seen=-1;
  for(let r=0;r<3*q;r++) if(r%3 && r%q)
    for(let m=0;m<2*q;m++) for(let j=0;j<=m;j++) if((j&m)===j){
      let x=r, good=true;
      for(let i=0;i<=m;i++){x+=i===j?a:b;if(x%3===0||x%q===0){good=false;break;}}
      if(good)seen=Math.max(seen,m);
    }
  const expected=t===1?q-3:Math.min(2*q-2-t,2**(1+Math.floor(Math.log2(q-2)))-1);
  if(seen!==expected)throw Error(JSON.stringify({H,q,t,seen,expected}));
}
```
