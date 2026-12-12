# The large-alphabet erosion bound is attained only at dyadic gaps

2026-12-12. This sharpens the [Pascal spike ladder](https://github.com/eliottcassidy2000/math/blob/2ef6e832da4a926460f2ed9306d727a19180a491/05-knowledge/results/littlewood_gilbreath_pascal_spike_dyadic_transient_20261212.md) and the [quaternary uniqueness result](https://github.com/eliottcassidy2000/math/blob/1e1a01dde073c939e32f3cefa94cef76f20b0395/05-knowledge/results/riemann_quaternary_gilbreath_periodic_census_and_unique_longest_tape_20261212.md). An n=j+1 site tape ends in a fixed literal 1 and has a zero right boundary; all symbols are initially in [0,M], j≥1. Entering the binary alphabet is exactly entering the eventual cycle.

**Theorem.** For **every M≥4**, the bound (M−1)j is attained if and only if **j is a power of two**. At dyadic j and **odd M≥3**, the unique tight tape is (M,0,…,0,1). For even M it need not be unique: at j=16 the tight counts for M=4,5,6 are respectively **8,487, 1, 2,420**. The number at M=2, j dyadic is 2^(j−1). In contrast M=3 has a unique maximizer at *every* gap, dyadic or otherwise.

## Forced first plateau

If the transient is (M−1)j, at time j−1 amplitude M must still be present, since a drop by then gives total at most (j−1)+(M−2)j. Its only possible site is zero: at every other site, the original length-j window includes the last 1 (with continued zero padding). The erosion lemma then forces the initial prefix through j−1 to use only 0 and M. At time j the tape has maximum ≤M−1 and must itself attain the entire remaining bound (M−2)j. In particular, whenever M−1≥2, its prefix is now pure {0,M−1}.

## Odd M≥5

The time-j prefix is even, so the parity word there is the impulse e_j. At time j−1 its inverse under D=I+S is the all-ones vector. Site zero is M, and the other symbols are odd and at most M−2. Two such odd symbols have difference at most M−3, so their consecutive differences cannot be M−1. Since the next prefix uses only 0 and M−1, all sites from 1 through j must agree at time j−1, hence are 1. Thus at time j the tape is precisely the single spike (M−1,0,…,0,1).

If j is not dyadic, put P=the least power of two ≥j, and r=j−1. There is a zero bit of r strictly below the highest place of P. The i-th zero bit, numbered from zero, is therefore at position at most log₂(P)−1+i. In the spike formula this gives deposit(k−1,~r)≤(k−1)P/2<(k−1)j for k≥2. The remaining spike transient, with k=M−2 decrements, is strictly less than kj. This contradicts tightness. If j is dyadic, D^j=I+S^j, so the unique initial parity with D^j q=e_j is e_0+e_j. The forced pure prefix makes this exactly the spike input, which does attain the bound. The same parity argument applies to M=3 at dyadic j.

## Even M

For M≥6, a tight tape must become a tight tape for the odd bound M−1 at time j, which already excludes nondyadic j.

At M=4 use the full-width M=3 uniqueness theorem instead. The initial parity of a tight M=4 input is e_j by purity. At time j it must be D^(−j)e_j, the unique tight M=3 phase. This requires D^(2j)e_j=e_j. The binary impulse has exact period P', the least power of two **strictly greater** than j. Divisibility P'|2j holds exactly when j is a power of two. Sufficiency for every even M at dyadic j is the original spike construction.

For even M≥4 and dyadic j there is an exact finite test across the 2^j possible pure prefixes. At time j−1 require x_0=M and x_1=…=x_j=1. This is sufficient by the odd spike at time j. It is necessary as well: the inner difference string must vanish to become that unique odd spike, and the final coordinate is fixed at 1. At M=2 only the top M at (time j−1, site zero) is required. Its cone is extreme throughout, so by the dyadic Pascal row j−1 this is just the odd-weight test on the pure prefix.

These are exact boundary-tape statements, not statements about prime rows. The nondyadic optimum below the strict bound and closed formulas for even-alphabet multiplicity are separate open targets here.

## Replay

Enumerating pure prefixes is exhaustive for equality by the first-plateau argument.
```js
const step=x=>x.map((v,i)=>Math.abs(v-(x[i+1]??0)));
const assert=(v)=>{if(!v)throw Error("check failed")};
function rare(j,M){
 let total=0;
 for(let mask=0;mask<2**j;mask++){
   let x=Array.from({length:j},(_,i)=>(mask>>i&1)*M);
   x.push(1);
   for(let t=0;t<(M-1)*j-1&&x.some(y=>y>1);t++)x=step(x);
   total+=+x.some(y=>y>1);
 }
 return total;
}
let tests=0;
for(let j=1;j<=10;j++)for(let M=2;M<=8;M++){
 const result=rare(j,M),dyadic=!(j&(j-1));
 if(M>=4)assert((result>0)===dyadic);
 if(M===3||M%2&&dyadic)assert(result===1);
 tests++;
}
const counts=[4,5,6].map(M=>rare(16,M));
assert(counts.join()==="8487,1,2420");
console.log({tests,counts});
```
