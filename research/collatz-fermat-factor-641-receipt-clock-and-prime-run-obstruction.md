# The Fermat factor 641 sharpens the aliquot receipt clock

2026-12-16. Combine the [aliquot 41-clock](https://github.com/eliottcassidy2000/math/blob/fc186761c9bdc7f67f63381d3aa234d507f719af/research/collatz-aliquot-pairs-lateral-port-and-aliquot-41-clock.md), the [marked multi-clock ledger](https://github.com/eliottcassidy2000/math/blob/d3ea08a298de0b6bc09649ac3b70f79c8aca3884/research/collatz-twenty-receipt-aliquot-11-19-41-phase-ledger.md) and the [signed fast-pair center](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md). The new modulus comes from
     
    9^5−8^5 = 26281 = 41*641,    2^32 ≡ −1 mod 641.

641 is Euler's factor of F5, not evidence for or against a sixth Fermat prime. Its multiplication chart has the same five fast-pair phases as 41 but reads many more affine carries.

## Exact slope lattice and shortest full identities

For a binary shortcut word of length l and odd count s, its affine continuation has slope 3^s/2^l and translation ±C/2^l. Affine identity means slope 1 *and* C=0 modulo the indicated board, on the whole residue ring. This is not an assertion of an integer orbit cycle or that a fixed marked start has that parity word.

**Joint slope law.** Modulo 41·641 the slope is 1 exactly when 5 divides l and 640 divides 2l−3s. To see this, 3 generates modulo 641 (3^320=−1, 3^128=357, by repeated squaring), and 2=3^470 there. Thus the slope condition is s≡470l mod 640. Modulo 41, the orders of 2 and 3 are 20 and 8, and 3²=2^15. Hence its condition is s even and l≡15(s/2) mod 20, which implies 5|l. On the 641 ledger 2l−3s then vanishes mod 640. Conversely 640|(2l−3s) implies s is even, and with 5|l it also implies 5|(s/2). Reducing l≡3(s/2) mod 320 then gives l≡15(s/2) mod 20. Finally 640|(2l−3s),5|l gives 3(s−470l)=0 mod 640, so the 641 condition follows too. Equivalently l=15a+320b, s=10a for integers a,b.

The first possible slope identity with s>0 is (l,s)=(15,10); the first with 2l≠3s is (335,10). For the first length, the full affine carry census is:
     
| Board | Number of identities among the 3,003 eligible words |
|---|---:|
| 41 | 93 |
| 641 | 3 |
| 41·641 | 3 |

The three words are the rotations (110)^5, (101)^5, (011)^5. Thus the Fermat factor eliminates 90 of the 93 short aliquot-clock identities without changing the clock period. The signs give the same census. Adding mod 11 makes the shortest length 30, where the full 11·41·641 bank has exactly 135 identities. Adding mod 19 instead makes the first full affine identity length **270**: below 335 every admissible slope has l=3t,s=2t, so 5|t and the order 18 of 9/8 mod 19 forces 90|t. The word (110)^90 attains it, as its affine center is fixed and its slope is the identity on the board. This is a whole-ring clock, not the marked zero-address return at 19² from the aliquot note.

### Exact replay
     
```js
function census(n,s,m) {
  const a=n>>1, b=n-a, pow=[1], H=new Map();
  for(let i=1;i<=n;i++) pow.push(pow.at(-1)*3%m);
  function run(k,f) {
    for(let v=0;v<2**k;v++) {
      let q=0,C=0,w="";
      for(let i=0;i<k;i++) {
        let z=v>>i&1; w+=z;
        if(z) {q++; C=(3*C+2**i)%m;}
      }
      f(q,C,w);
    }
  }
  run(b,(q,C,w)=>{
    const key=q+":"+2**a*C%m, row=H.get(key)??[];
    row.push(w); H.set(key,row);
  });
  let total=0, hits=[];
  run(a,(q,C,w)=>{
    if(q>s||s-q>b) return;
    const key=(s-q)+":"+((m-C*pow[s-q]%m)%m);
    for(const v of H.get(key)??[]) {total++; if(total<=3) hits.push(w+v);}
  });
  return [total,hits];
}
for(const [n,s,m,k] of [[15,10,41,93],[15,10,641,3],
                       [15,10,41*641,3],[30,20,11*41*641,135]]) {
  const [got,hits]=census(n,s,m);
  if(got!==k) throw Error([n,m,got]);
  if(n===15&&m!==41&&!hits.every(w=>["110","101","011"].some(v=>w===v.repeat(5))))
    throw Error(hits);
}
```

The combine equation is C_(uv)=3^s(v) C_u+2^length(u) C_v and the modular key is exact. This borrows the retained carry from the reverse compiler, not just its step count.

## What happens if one uses those same residue boards on actual primes?

Here is a rigorous obstruction to **height-independent** run exclusions, even under a bound on the gaps inside the block. Let Q≥4 be any fixed even modulus, for example 2·11·19·41·641, and fix depth D≥1 and width W≥1. [Freiberg, Theorem 1.2](https://arxiv.org/pdf/1311.5319) gives infinitely many strings of at least D+W consecutive primes all in a chosen reduced class mod Q, with span at most a constant B(Q,D+W); one may use at least three primes and truncate if necessary. There are only finitely many gap vectors of that length and bounded span, so one exact gap vector repeats infinitely often. The absolute-difference rule starting at the prime row then gives the same integer triangular patch on every recurrence at rows ≥1, all entries divisible by Q; at depth D it still has width W. Every entry of the patch is ≤B, since taking absolute differences of nonnegative numbers in [0,B] stays in [0,B].

Thus bounded gaps do not by themselves forbid arbitrarily long *fixed* parity and odd-divisibility blocks at arbitrarily late prime places. The bound B depends on the desired depth and width. The argument neither gives a growing-depth rate relative to the prime index nor says anything about the special leading-one boundary. In particular it does not prove a Cramér-scale gap bound or refute a scale-sensitive upper estimate. The remaining proof must use position, scale or extra noncongruence information, not the number of independent colors on a finite residue board.
