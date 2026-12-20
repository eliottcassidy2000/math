# Base 17 attains the full 24Z tie-sum lattice, first at eleven digits

The [universal odd-base construction](https://github.com/eliottcassidy2000/math/blob/2f03402823823f530dee88572774a69f4c319642/research/pascal-odd-tie-universal-construction-and-sum-lattice.md) left 24 and 48 as possible lattice generators in base 17. The generator is exactly **24**. A shortest nonzero-sum tied word is the following length-eleven centered block in matrix-product order:

    (8,0,8,0,1,−5,4,−2,8,−4,6).

Its centered sum is 24, and with K(2x)=[[2x,17],[1,0]] its product is exactly

    [[2623542, −41008811], [−667879, −2623542]].

Two zero contractions replace (8,0,8,0,1) by the aggregate 17 and a scalar 17², leaving a concrete seven-factor trace-zero test even though the original seven-digit obstruction 4q−1=67 is prime. The usual [all-period mod-24 law](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md) and the lattice property now give equality. Directly, two repetitions of the witness give a scalar and add 48, and the witness or its centered negation supplies the odd coset; the singleton zero supplies the remaining even coset.

## Minimality of the length

The length-five and shorter [classification](https://github.com/eliottcassidy2000/math/blob/e5304e2ef84aa3b789a39284b486737e71f6e50f/research/gauss-pascal-odd-period-parity-ties-five-and-seven.md) rules out nonzero sums; at seven the [prime gate](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) rules them out. At nine the [exact marked test](https://github.com/eliottcassidy2000/math/blob/518ac57a7c5311759c38f242c3d4170ac944935d/research/pascal-period-nine-nonzero-ties-beyond-period-seven.md) is exhaustive since 67 is prime. Here is a compact replay of its zero count and of the new witness.

```js
const q=17, h=8;
let count=0;
for(let b=-h;b<=h;b++) for(let e=-h;e<=h;e++) {
  const z=4*b*e+b+e;
  if(!b || !e || z%q) continue;
  const B=z/q;
  for(let c=-h;c<=h;c++) {
    if(!c) continue;
    const d=-((4*b+1)*c+q*(B+1))/(4*B*c+4*e+1);
    if(Number.isInteger(d) && d && Math.abs(d)<=h && q+b+c+d+e)
      count++;
  }
}
if(count!==0) throw new Error('nine-digit tie');
let [a,b,c,d]=[1n,0n,0n,1n], sum=0n;
for(const x of [8n,0n,8n,0n,1n,-5n,4n,-2n,8n,-4n,6n]){
  [a,b,c,d]=[2n*x*a+b,17n*a,2n*x*c+d,17n*c];
  sum+=x;
}
if(a+d!==0n || sum!==24n) throw new Error('bad witness');
```

This resolves base 17 in the formal Pascal carry model, not arbitrary base generators or prime adjacency.
