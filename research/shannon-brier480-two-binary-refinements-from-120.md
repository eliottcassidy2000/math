# Two binary refinements repair the sharp period-120 Brier deficit

The [sharp period-120 two-subwheel theorem](https://github.com/eliottcassidy2000/math/blob/64b8b156794a7b0fa40af5407569c14c5861f839/research/shannon-period120-two-subwheel-brier-sharp-six-holes.md) gives an optimal placement with six holes on the two signs, phases 23,39,71,119 on k·2^n−1 and 18,78 on k·2^n+1. Extend this *particular* arrangement to period240, where its holes repeat twice. The six new primes whose orders divide 240 but not 120 are
```
257 (16), 97 (48), 673 (48), 4278255361 (80),
394783681 (240), 46908728641 (240).
```
An exact finite set-cover DP on the twelve lifted holes finds maximum repair 11 of 12, with one witness bank of first-sign residues 7,6,47,18,78,138 respectively. The only remaining hole is first-sign phase159 mod240. This is optimal **relative to this fixed original placement**, not an impossibility result for every period240 Brier cover.

Now double again. That single old hole lifts to phases159 and399 mod480. Add prime65537, order32, with first-sign phase31, and prime193, order96, with first-sign phase15. The former covers159, the latter399. All other phases were already covered; the two new tests may additionally hit other phases. This constructs an explicit Brier number on period480 with 23 named guard primes:

```
555404620007962864007334172723995889300086692481312973435319370772075177468483
```

The full coefficient progression has difference
```
2979761896571403725989974624412587946527288232648096780543230824469877797796770
```
All positive members of this progression exceeding the largest guard prime are Brier numbers. The displayed representative does. The construction gives a concrete two-binary-level repair of a provably optimal smaller grid, not a smallest-known Brier number or least period claim. For background on the CRT method see the primary [2023 INTEGERS paper](https://math.colgate.edu/~integers/x75/x75.pdf#page=3).

## Exact certificate
```js
const A=[{"p":"3","r":2,"b":1,"m":1,"plus":0,"minus":1},{"p":"7","r":3,"b":0,"m":3,"plus":null,"minus":1},{"p":"5","r":4,"b":2,"m":1,"plus":1,"minus":3},{"p":"31","r":5,"b":0,"m":5,"plus":null,"minus":2},{"p":"17","r":8,"b":3,"m":1,"plus":3,"minus":7},{"p":"11","r":10,"b":1,"m":5,"plus":5,"minus":0},{"p":"13","r":12,"b":2,"m":3,"plus":8,"minus":2},{"p":"151","r":15,"b":0,"m":15,"plus":null,"minus":9},{"p":"41","r":20,"b":2,"m":5,"plus":18,"minus":8},{"p":"241","r":24,"b":3,"m":3,"plus":7,"minus":19},{"p":"331","r":30,"b":1,"m":15,"plus":21,"minus":6},{"p":"61681","r":40,"b":3,"m":5,"plus":7,"minus":27},{"p":"61","r":60,"b":2,"m":15,"plus":26,"minus":56},{"p":"1321","r":60,"b":2,"m":15,"plus":14,"minus":44},{"p":"4562284561","r":120,"b":3,"m":15,"plus":63,"minus":3},{"p":"257","r":16,"b":4,"m":1,"plus":7,"minus":15},{"p":"97","r":48,"b":4,"m":3,"plus":6,"minus":30},{"p":"673","r":48,"b":4,"m":3,"plus":47,"minus":23},{"p":"4278255361","r":80,"b":4,"m":5,"plus":18,"minus":58},{"p":"394783681","r":240,"b":4,"m":15,"plus":78,"minus":198},{"p":"46908728641","r":240,"b":4,"m":15,"plus":138,"minus":18},{"p":"65537","r":32,"b":5,"m":1,"plus":31,"minus":15},{"p":"193","r":96,"b":5,"m":3,"plus":15,"minus":63}], N=480;
const K=BigInt("555404620007962864007334172723995889300086692481312973435319370772075177468483"), modulus=BigInt("2979761896571403725989974624412587946527288232648096780543230824469877797796770");
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r}
let mp=2n;
for(let p of A){let q=BigInt(p.p);for(let d=2n;d*d<=q;d++)if(q%d===0n)throw Error("nonprime");
 let a=2n%q,r=1;while(a!==1n){a=a*2n%q;r++}if(r!==p.r||N%r)throw Error("order");
 if(p.plus!==null&&(K*pow(2n,BigInt(p.plus),q)-1n)%q!==0n)throw Error("minus");
 if(p.minus!==null&&(K*pow(2n,BigInt(p.minus),q)+1n)%q!==0n)throw Error("plus");mp*=q;}
if(mp!==modulus||!(K&1n))throw Error("CRT modulus");
let C=[],D=[];
for(let i=0;i<N;i++){C[i]=A.filter(g=>g.plus!==null&&i%g.r===g.plus).length;D[i]=A.filter(g=>g.minus!==null&&i%g.r===g.minus).length;}
if(C.includes(0)||D.includes(0))throw Error("hole");
console.log({coveredMinus:C.length,coveredPlus:D.length,k:String(K),modulus:String(modulus)});
```
At 480 the first sign has hit histogram 300 singles,160 doubles,20 triples; the second has 228 singles,148 doubles,22 triples,48 quadruples,19 quintuples,14 sextuples,1 septuple. This asymmetry is an actual local-to-global repair effect.

The first repair stage is a tiny set-cover computation: each new even-order prime can take any first-sign residue r and its second-sign residue r+d/2. Encode its hits to the twelve marked holes as a 12-bit mask, choose at most one such mask per prime, union in a DP. Maximum popcount11 with all six primes. This is a concrete transfer of the [Gilbreath erasure-mask method](https://github.com/eliottcassidy2000/math/blob/438162778c08f80fe99a5d651fdf40acf9bb4f17/research/shannon-riesel-critical-wheel-exact-two-coverage-pareto.md), and geometrically the remaining one marked phase is like a missed contact in an otherwise covered CRT chart.
