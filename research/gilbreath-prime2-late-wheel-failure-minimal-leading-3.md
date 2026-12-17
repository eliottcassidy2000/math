# A fixed wheel permits arbitrarily late first failure by the smallest margin

The [prime-through-20-million fixed-wheel countermodels](https://github.com/eliottcassidy2000/math/blob/5774075131495c2a25d0546d7f26347df865a1b6/research/gilbreath-prime2-arbitrarily-late-wheel-failure-after-primes-through-20-million.md) gave first failing leading entries 87 and 31. At different phases of those same binary tails, both wheels give the **smallest possible failing leading value, 3**, with the same bounded gaps and the same exact initial prime prefix.

| Wheel Q | Advance from the old phase | Old charge S | Pulse half-gap | First failing row, plus any multiple of 2^21 |
|---:|---:|---:|---:|---:|
| 105 | 122 | 636,193 | 636,195 | 2,097,437 |
| 1,155 | 266 | 636,403 | 636,405 | 2,099,669 |

The pulse is exactly one unit above the old entrance ceiling S+1. The same parity, wheel, and bounded-gap requirements therefore cannot even forbid an isolated first failure that exceeds the ceiling by one. The future tape contains composites; this is not a counterexample on the primes.

## Phase transport

Let U denote the finite binary row at the certified drain depth R, supported at indices 0,…,K, and keep the old endpoint half-gap index n. At fixed support index i let v_i(n)=(Δ^(n−R−i)U)_i, with odd entries identified with 1. All nonzero deep controls are among these v_i. At these late indices the shallow controls are unchanged, and the total charge is Q+Σ_i v_i(n). Over F₂,

    v_i(n+1) = v_i(n) + v_(i+1)(n)

because applying one difference adds the term starting one index farther right at the same old depth. The zero-extended vector is therefore updated by one nilpotent shift plus identity; it has period dividing 2^21, as in the original construction. This update is in support order, not in the physical driver's depth order. The pulse leaves phase unchanged modulo the wheel as its gap is still a multiple of Q. It is S+2, so the new normalized apex is 2 and the ordinary leading value is |1−4|=3.

## Exact replay

Use the earlier linked sieve, seam checks, and Pascal transform. Immediately after the line computing S insert this independent support-order advance:

```js
const V=new Uint32Array(Math.ceil((K+1)/32));
for(let i=0;i<=K;i++)V[i>>>5]|=row[L-1-i]<<(i&31);
const [j,charge,pulse,fail]=Q===105?[122,636193,636195,2097437]:
                                    [266,636403,636405,2099669];
for(let k=0;k<j;k++){
 for(let i=0;i<V.length-1;i++)V[i]^=(V[i]>>>1)|(V[i+1]<<31);
 V[V.length-1]^=V[V.length-1]>>>1;
}
const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
if(Q+V.reduce((s,x)=>s+pop(x),0)!==charge||pulse%Q||pulse!==charge+2||
   L-1+R+j+3!==fail)throw Error("phase");
```

No earlier synthetic append in each construction fails, since until this specified pulse the continuation is exactly the verified good background. The calculation does not claim these are the first such phases among all possible good backgrounds.
