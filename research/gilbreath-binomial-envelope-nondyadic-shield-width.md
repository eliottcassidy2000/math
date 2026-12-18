# A binomial envelope rules out minimum-log width for a band of nondyadic shields

Write w(M) for the least fixed prefix width that keeps the left wall in {0,1} against every infinite 0/M tail. For even M and any safe wall w_t of a width-m shield, one has

    M ≤ 2 min_t Σ_(j=0)^(m−1) binom(m−1,j) w_(t+j).

In particular, **if the wall is not constant one**, then

    M ≤ 2^m − 2 binom(m−1, floor((m−1)/2)).

It follows that, for k=ceil(log₂ M) and even nondyadic M in the band

    2^k − 2 binom(k−1, floor((k−1)/2)) < M < 2^k,

one needs at least k+1 prefix entries. This applies to every even cap of the form 2^k−2, k≥3. It supplies a uniform lower bound, not exact widths for all nondyadic caps. These are universal-shield statements in the synthetic extremal-tail model.

## The time-weighted boundary, not just the largest column

Let x_i(t) be the entry at column i after t folds. The defining identity gives x_i(t)≤x_(i−1)(t)+x_(i−1)(t+1). Iteration bounds it by the binomial sum of wall entries with order i. For even M the 0/M tail has fixed zero parity, so any safe wall equals one common Pascal parity tape, periodic from tick zero with a power-of-two period. This is the [exact period observation](https://github.com/eliottcassidy2000/abstract-structures/blob/2b5991fc2c039604f2f1c4d75b5fe080b6b61bab/abstract-concepts/gilbreath-nondyadic-shield-wall-period-and-width.md).

At any chosen time t≥1, both terminal values a and M−a are possible: keep the same drive history through t−1, then choose the last drive 0 or M. Each drive history corresponds to some extreme tail by inverse Pascal. The same wall-window bound applies to both terminal values, and their maximum is at least M/2. This gives the displayed envelope. If the wall has even one zero, periodicity lets us align it with the central binomial coefficient at a positive t, giving the second bound.

A width k=ceil(log₂ M) shield in the strict band must consequently have constant-one wall. For such a wall the [constant-one reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/ddaba656f3d4c5649278be7bc388fd4a4760b816/abstract-concepts/gilbreath-shield-widths-through-32-and-free-doubling.md) removes the initial 1 and divides the rest by 2, producing a width-(k−1) shield at cap M/2. The ratio M/2^k is unchanged, and the normalized central coefficient binom(n,floor(n/2))/2^n does not decrease as n decreases. For example, this follows from adjoining one fair coin: the maximum atom of its convolution cannot increase. Hence the strict band condition keeps forcing constant-one walls at every even halving. At the final odd cap the odd part is ≥3, because M was nondyadic. This contradicts [the odd-cap adversarial extension](https://github.com/eliottcassidy2000/abstract-structures/blob/0919150a5077055853d981ea0e40f129117faaaa/abstract-concepts/gilbreath-odd-cap-extremal-suffix-no-finite-shield.md).

## An independent upper composition

If A is a shield for cap R and B for cap M, the concatenation A followed by R times B is a shield for cap RM, of width |A|+|B|. Indeed the suffix consisting of R times B and a 0/RM tail has left boundary in {0,R}, and therefore presents only admissible drives to A at all times. If R is even, its wall equals A's wall by the fixed-parity identity independently of the choice of B. This proves w(RM)≤w(R)+w(M) when the component shields exist. It does not imply additivity. The exact cap-6 and cap-10 witnesses give an eight-entry shield for 36 and a ten-entry shield for 60. The replay below checks these witnesses under both drives at all reachable strip states, as well as printing the caps excluded at width m by the binomial band.

```js
function live(M,a){
 const Q=[a],seen=new Set([a.join(",")]);for(let j=0;j<Q.length;j++){
 const b=Q[j];if(b[0]>1)throw Error([M,b]);for(const d of [0,M]){
   const c=b.map((x,i)=>Math.abs(x-(b[i+1]??d))),key=c.join(",");
   if(!seen.has(key)){seen.add(key);Q.push(c);}
 }
 }return Q.length;
}
function bin(n){let a=[1n];for(let t=0;t<n;t++)a=[0n,...a].map((x,i)=>x+(a[i]??0n));return a;}
const A=[1,1,0,3],B=[1,0,1,2,0,5];
const compose=(R,a,b)=>a.concat(b.map(x=>R*x));
console.log({A:live(6,A),B:live(10,B),AA:live(36,compose(6,A,A)),AB:live(60,compose(6,A,B)),BA:live(60,compose(10,B,A))});
const rows=[];for(let m=3;m<=12;m++){
 const C=bin(m-1)[Math.floor((m-1)/2)],P=1n<<BigInt(m);rows.push([m,String(P-2n*C+2n),String(P-2n)]);
}
console.log(rows);
```

## Archive crosswalk

- [June Pascal transport in positive cones](https://github.com/eliottcassidy2000/math/blob/d67036ef692c8851deb24e939e56173638801110/01-canon/theorems/THM-2830-disjoint-positive-adjacent-cone-factorial-moment-three-detection.md): keep the nonnegative Pascal weights throughout transport. Here a single missing wall bit costs its positional binomial mass; a crude maximum would miss the obstruction.
- [September moving Collatz ballot barrier](https://github.com/eliottcassidy2000/math/blob/d72161a941a5192bad9791a694edefc3f214036b/01-canon/theorems/THM-4499-thin-divergence-is-little-o-of-x-to-the-h-star.md): the moving boundary is the controlled read rather than a global height cap. This analogy does not transport a prime or orbit estimate.
- [November rooted boundary resources](https://github.com/eliottcassidy2000/math/blob/7d6488d4c24b4cafc629bcd3e3e189dbe68b4031/05-knowledge/results/session273_tournament_foundations_20261111/OPEN_QUESTIONS.md): an output must satisfy the exact input alphabet of the next piece. The scaled inner wall here supplies precisely {0,R}; a scalar period alone would not establish composability.
