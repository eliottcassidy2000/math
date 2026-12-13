# The eight divisor-row orientations of the fixed-prime return

The [prime-exit/reciprocity card](https://github.com/eliottcassidy2000/abstract-structures/blob/dc942db68354fc115c7dfecfceecf03be0dfd65a/abstract-concepts/prime-square-sum-exits-and-reciprocity-gates.md) distinguishes an undirected square contact from the oriented divisor-row test. Apply this to [Euler's fixed-prime relay](https://github.com/eliottcassidy2000/abstract-structures/commit/ea589ea711bdf7d7dd11eaf1bcec032922440e41), from 43 through 28181, 719, 26177 to 67. Even a prime-only induced path retains no guarantee that its square labels give witnesses in either direction.

| Target p | Opposite modulus q | Proposed x | Type I completions | Type II completions |
|---:|---:|---:|---:|---:|
| 43 | 28181 | 7056 | 0 | 0 |
| 28181 | 43 | 7056 | 6 | 2 |
| 28181 | 719 | 7225 | 0 | 0 |
| 719 | 28181 | 7225 | 0 | 0 |
| 719 | 26177 | 6724 | 0 | 0 |
| 26177 | 719 | 6724 | 0 | 0 |
| 26177 | 67 | 6561 | 0 | 0 |
| 67 | 26177 | 6561 | 0 | 0 |

Only 28181→43 gives a usable row, and it supports **both divisibility types**. Example: 4/28181 = 1/7056 + 1/4734408 + 1/198845136. The counts identify completions up to exchanging the last two denominators. None of the four edges supplies a denominator for 4/43 or 4/67. This is a finite relay test, not an obstruction to all prime relays or an advance in the unconditional solution count for arbitrary p.

For each orientation set x=(p+q)/4 and b=px. Here p does not divide x. Check all positive factorizations t(b²/t)=b² with t≡−b mod q; the second residue follows since gcd(b,q)=1. The powers of p in t are 0,1,2 and the complementary divisor pairs 0 with 2. A factor of p to degree 1 corresponds to both other denominators divisible by p; degrees 0 and 2 make exactly one divisible by p. Replay uses exact integer arithmetic and explicitly checks the output equation.

```js
const P=[43n,28181n,719n,26177n,67n];
const div=n=>{const D=[];for(let d=1n;d*d<=n;d++)if(n%d===0n){D.push(d);if(d*d<n)D.push(n/d);}return D;};
for(let i=0;i<4;i++)for(const [p,q] of [[P[i],P[i+1]],[P[i+1],P[i]]]){
  if((p+q)%4n)throw Error("not a square contact");
  const x=(p+q)/4n,b=p*x;
  if(x%p===0n)throw Error("p divides x");
  const F=new Set(), counts=[0,0];
  for(const e of div(x*x))for(let j=0;j<=2;j++){
    const t=p**BigInt(j)*e;
    if((t+b)%q)continue;
    const y=(t+b)/q,z=(b*b/t+b)/q;if(4n*x*y*z!==p*(x*y+x*z+y*z))throw Error("witness");
    const key=[y,z].sort((a,b)=>a<b?-1:a>b?1:0).join(",");
    if(!F.has(key))counts[+(j===1)]++;
    F.add(key);
  }
  console.log(String(p),String(q),String(x),...counts,[...F]);
}
```

## The minimum-peak four-edge relay gives the same directional warning

Apply the same replay with P = [43n,857n,7607n,1229n,67n], the [minimum-peak private four-edge relay](https://github.com/eliottcassidy2000/math/commit/3f7039a92dbfd25dc3bc647870fc729bc8d03f30). The square denominator rows are 225, 2116, 2209 and 324. Again exactly one of eight orientations works, this time 857→43, and only Type I: 4/857=1/225+1/4500+1/1285500. The other seven orientations have zero completions in both types.
