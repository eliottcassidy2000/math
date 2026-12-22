# Five-odd backward lift in the bounded-cooling Collatz join register

This is a ballot-constrained extension of [the dual zero-carry automaton](https://github.com/eliottcassidy2000/math/commit/97b83f7be6ddb86a700b677bfccc423b2fc99fed) and [Hadamard's named-displacement terminal trim](https://github.com/eliottcassidy2000/math/commit/78ab6f9258ed54a3c66faf7ba88952e674597fa0). Unlike an unrestricted carry observer, the input is required to start odd, have an isolated first zero, and have strictly increasing multiplier relative to its initial multiplier at every nonempty prefix (3^o>2^t). This does not require that every individual step rises.

For such a word with e zeros, let D_e be the positive integer differences F(output)-F(input), with F=Σ_j 2^j(2/3)^a_j. The output has the same odds and evens, with no ballot or initial-parity constraint. The following are exact over *all* odd lengths:
    
    e   reachable states   |D_e|   max D_e   max v_3(D_e)
    1   2   0   -   -
    2   8   0   -   -
    3   20   0   -   -
    4   48   0   -   -
    5   123   0   -   -
    6   356   3   3   1
    7   1045   5   6   1
    8   2848   6   6   1
    9   7415   13   15   2
    10   18692   31   47   3
    11   45469   55   71   3
    12   108175   130   287   3
    13   252335   245   383   5
    14   576901   458   679   5

Consequently the first cooling budgets allowing a genuine smaller-start lift across O=1,2,3,4,5 previous odd letters are **6,9,10,13,13**, respectively. In particular the fourth and fifth backward odd levels enter together, not one step apart. No receipt with e<=12 in this class has even four previous odds of lift. At e=13 the sole positive displacement divisible by 243 is exactly 243.

## Exact certificate

The following JS reproduces the table through e=14 using integer carry arithmetic (all Numbers are exact at these bounds). For each e, closure under the ternary carry step obtains every feasible high-exponent state. Let K be the smallest positive integer with 2^(K+e)<3^K. At all exponents i>=K the ballot constraint is automatic because at most e zeros precede or occur at i. At lower exponents the transition demands 2^(i+r)<3^i where r counts input zeros not yet read at that exponent. Shorter words can be padded by common *trailing odd steps*, i.e. empty high-exponent slots, without changing either F or the ballot predicate. Thus a single closure followed by K-1 low slots exhausts all word lengths. The output may have s remaining zero labels at exponent zero; consume them with **no** additional division. The input must have r=0, and last=1 encodes its isolated first zero.

```js
for(let e=1;e<=14;e++){
 const init=[e,e,0,0], key=t=>t.join(","), U=new Map([[key(init),init]]), queue=[init];
 const next=(t,add)=>{let[r,s,c,last]=t;
  for(let u=0;u<=r;u++)for(let v=0;v<=s;v++){
   let x=c+2**s-2**(s-v)-2**r+2**(r-u);
   if(x%3===0)add([r-u,s-v,2*x/3,u||last])
  }
 };
 for(let h=0;h<queue.length;h++)next(queue[h],t=>{
  let k=key(t);if(!U.has(k)){U.set(k,t);queue.push(t)}
 });
 let K=1;while((1n<<BigInt(K+e))>=3n**BigInt(K))K++;
 let D=U;for(let i=K-1;i>=1;i--){
  let E=new Map;for(let t of D.values())if((1n<<BigInt(i+t[0]))<3n**BigInt(i))
   next(t,t=>E.set(key(t),t));D=E
 }
 let ds=[...new Set([...D.values()].filter(([r,s,c,last])=>r===0&&last===1&&c+2**s-1>0)
   .map(([r,s,c])=>c+2**s-1))].sort((a,b)=>a-b);
 let v3=n=>{let v=0;while(n%3===0){n/=3;v++}return v};
 console.log(e,U.size,ds.length,ds.at(-1),ds.length?Math.max(...ds.map(v3)):-1)
}
```

## Physical example

A witness with 23 odds and 13 zeros is
    w  = 111111101111101011011101001000011100
    w' = 001100000100110111111111011111011101

The legal sources 42577743487 and 42577743244 join at 58329956945. These hold in the same pair of cylinders after adding any nonnegative multiple of 2^36 to both. The first word obeys the strict multiplier fence. This is not a mere modular-table alias: the carry difference is 243*3^23 and the same endpoint is an integer.

For any fixed legal earlier parity word with T steps and O<=5 odds, varying the common lift parameter of the local example solves the earlier-prefix output congruence modulo 3^O because 2^36 is a unit there. The inverse starts then differ by 243*2^T/3^O. In particular, attaching five earlier odd steps to the example using lift parameter k=94 gives starting integers 856257916927 and 856257916895, which share the initial five odd steps and join at 8907788766683 after 41 shortcut steps each. The larger source has no earlier height drop along this marked word. No infinite descent is inferred.

## Archive transfer

* [THM-2322, local hostile toothpick ladder](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/01-canon/theorems/THM-2322-local-hostile-c3-toothpick-ladder.md): the local double Fourier mark stays fixed along exact arithmetic rays. Here the literal join has the two marked source cylinders and the whole 2^36 progression; a further mod 3^5 choice attaches a fixed previous history.
* [Nonunit frieze pivot precision](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/frieze-nonunit-pivot-exact-precision-loss.md): instead of identifying by the reduced edge minors, use the surviving lattice mark. In this carry problem v_3(d) is the precise number of previous odd letters that the comparison can cross; it is not recoverable from the mere fact d is integral.
* [248-gap Gilbreath boundary toll](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/gilbreath-248-gap-boundary-toll.md): after the hidden toll cap is certified the endpoint has a simple formula. Here the high exponent range is likewise exactly summarized only after the ballot threshold K and reachability closure are supplied. Unlike an actual prime-gap tail, this closure is finite at fixed cooling budget.
