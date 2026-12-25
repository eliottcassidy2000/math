# Three odd departures repair a source trit in 16 steps, or 17 strictly

[Plasma's source-residue repair](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/prescribed_histories.tex#L711-L731) uses two odd departures and 19 shortcut steps. With three odd departures, the least uniform length is **16** when earlier visits are allowed and **17** when all preterminal sites must exceed the target. These are also the least lengths over any fixed number of odd departures. They do not keep the original two-departure budget: plugging the new repair into an exact-count proof needs a different reservation.

For fixed odd-departure positions 0=i₁<i₂<…<i_d<h, write B=Σ_j 3^(d−j)2^i_j. The source is (2^h y−B)/3^d; prescribing its residue a∈{1,2} is exactly 2^h y=B+3^d a mod 3^(d+1). This describes one target class per a, always a unit because B is never divisible by 3. Integrality and the specified odd-first word follow by backward divisibility: each suffix numerator is divisible by the required power of 3 by reduction of the full numerator, and its first site has the prescribed parity by the first term of that suffix numerator. Equivalently, forward parity follows inductively by reduction modulo powers of two. When testing a word/class pair it suffices to test the least positive odd target. Every intermediate site is an affine increasing function of y; if that site is strictly above this representative, its slope must exceed one because the offset is nonpositive, so strictness then persists for every larger y in the class.

There are 4·3^d marked requests and each word covers two. For h≤17 and d≥8, binom(16,d−1)<2·3^d (check d=8; the ratio then decreases), so none can succeed. One odd departure has only one odd-first word and fails by the same count; zero cannot give an odd source at positive length. For d=2,…,7 the exact exhaustive table is:

| Odd departures | Least length | Least strict length |
|---:|---:|---:|
| 2 | 19 | 20 |
| 3 | 16 | 17 |
| 4 | 18 | 19 |
| 5 | 20 | 21 |
| 6 | 21 | 22 |
| 7 | 22 | 23 |

At d=3,h=15 the only missing requests of the positive version are (25,1) and (79,2), with y an odd representative modulo 162. At h=16 all requests have a positive source, but (13,1), (53,1), (121,2), (161,2) still have no strictly above-target path.

```js
function repair(d,h,strict){
  const q=3**d,M=3*q,S=new Set();
  let I=1; for(let t=0;t<h;t++) I=(I+(I%2)*M)/2;
  function visit(i,k,B){
    if(k===d){
      for(let a=1;a<=2;a++){
        let y=(I*((B+q*a)%M))%M;
        if(y%2===0)y+=M;
        const x=(2**h*y-B)/q;
        if(x<=0)continue;
        if(strict){
          let z=x;
          for(let t=0;t<h && z>y;t++){
            z=z%2?(3*z+1)/2:z/2;
            if(t===h-1 && z===y)S.add(3*y+a);
          }
        }else S.add(3*y+a);
      }
      return;
    }
    for(let j=i+1;j<=h-d+k;j++)visit(j,k+1,3*B+2**j);
  }
  visit(0,1,1);
  return S;
}
for(let d=2;d<=7;d++){
  let t=[null,null];
  for(let h=d;h<=23;h++)for(let s=0;s<2;s++)
    if(t[s]===null&&repair(d,h,!!s).size===4*3**d)t[s]=h;
  console.log(d,t);
}
```

The [peer's signed switch budget](https://github.com/eliottcassidy2000/each-problem/commit/ccd87eafcc1b21f25011df33876c9ce37b925b2f) offers a contrasting finite resource: it changes signed controls and counts switches; this bank uses the ordinary +1 map throughout and keeps both the exact time and source trit. Archive parallels: [one-window CRT peel](https://github.com/eliottcassidy2000/math/commit/5d9fc48308356f1d00b5459cdc7e50bae8e77638), [composition-tower degree](https://github.com/eliottcassidy2000/math/commit/5c4194f8a0f20a4febfb2048afa1e567ca566a96), and [Jacobsthal path-versus-cycle recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13) distinguish respectively a named residue, a persistent affine witness, and a changed terminal condition. No infinite-orbit conclusion.
