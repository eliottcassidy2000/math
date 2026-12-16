# Adaptive repair of one Pascal bit costs popcount(k) at the two-width boundary

This refines the [adaptive third-width series-class repair](https://github.com/eliottcassidy2000/abstract-structures/blob/e9f10c6816ea41b08cd0a7dd7f36b69e27d53eda/abstract-concepts/gilbreath-adaptive-third-width-series-class.md), which recovers the *whole* overlap row, and complements the [fixed target-only cut budgets](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md). Here the initial exact interval bank is unchanged, at most one report may be wrong, and the goal is only one known binary linear target of the true overlaps. No prime wall height is bounded.

## A cyclic target-only decision lemma

If cycle sums are consistent the connected bridgeless bank already supplies the answer. Otherwise the one error has been spent. As in the cited repair theorem, its candidate series class forms one quotient cycle, and every new exact interval tests membership of the error in a cyclic arc. Label each possible error edge by the binary target value for the corresponding corrected row. Let R be the number of changes around this cyclic label word (R=0 for a constant word).

The exact additional adaptive cost, with every interval available, is
```
ceil(log2(R+2)) − 1.
```

**Lower bound.** Every originally adjacent pair of unlike labels must be separated somewhere in the decision tree. At any one node the interval query has just two circular boundaries, so it can separate at most two such original pairs which were not separated already. A depth-q binary tree has at most 2^q−1 internal nodes, whence R≤2(2^q−1). When proving worst-case realizability, use the cited unit-error construction on widely spaced increasing overlaps: moving the error around the class changes prefix values by an indicator of an arc component, hence changes each overlap by at most one. All candidate overlap rows can therefore already be realized by nonnegative increasing tapes. This does not impose the much stronger prime-2 parity shape or consecutive-prime realizability.

**Upper bound.** If a cyclic word is not constant it has an even number of runs, alternating in label. If R≤2(2^q−1), split its whole runs into two cyclic arcs containing odd numbers a,b of runs, with a,b≤2^q−1. Such a split exists because a+b is even, at least two and at most 2(2^q−1). Each resulting circular candidate word merges its two same-label end runs, leaving a−1 or b−1 changes, at most 2(2^(q−1)−1). Induct; a one-run arc is already a leaf. The retained candidates always inherit the original circular order; any circular arc of that subsequence is the intersection with an available original interval query. This is why there can be a one-round saving even over binary search on the runs.

For a Pascal target modulo 2 computed from integer overlaps, write its coefficients on prefix registers as the coefficient jumps. Moving the candidate error one edge around the quotient cycle shifts the correction by the cycle discrepancy at the intervening contracted vertex, up to sign. Thus for an odd discrepancy, R is exactly the number of quotient vertices carrying an odd sum of prefix charges. For an even discrepancy R=0.

## Closed form at N=2k+1

Use every initial width-k and width-(k+1) pool on the N overlap sites, k≥2. To recover the scalar Pascal contribution modulo 2 take weights binom(N−1,i); its prefix charges modulo 2 are binom(N,i), by Pascal addition. The fixed bank is the [theta graph of three paths](https://github.com/eliottcassidy2000/abstract-structures/blob/e9f10c6816ea41b08cd0a7dd7f36b69e27d53eda/abstract-concepts/gilbreath-adaptive-third-width-series-class.md#tight-two-width-boundary). Each short path has one internal vertex, 0 or N, and both are charged, so its cost is one. The long class contracts the two short paths to one vertex containing exactly the prefix sites 0,k,k+1,N. Their total charge is even by reflection. All other long-class vertices remain separate. Therefore
```
R_long = 2^popcount(N) − 2 − 2·1_{binom(N,k) odd}.
```
Writing s=popcount(k), popcount(N)=s+1. By Lucas, binom(2k+1,k) is odd iff k AND (k+1) is zero, i.e. k is a Mersenne number. If it is not, the cost formula on the long class gives s; if it is, s≥2 and the formula still gives s. Taking the short classes into account, the **sharp worst-case number of new adaptive exact interval queries for this one contribution is popcount(k)**.

For k=64 that is **one** extra interval on 129 overlap sites, versus **seven** for reconstructing the whole row. The target can be the contribution of this row to an apex modulo four after multiplying the overlaps by two; one still needs the other rows and the seed term for that apex. Pricing just a single target bit is not pricing all wall heights.

## Replay

The first check below compares the circular rule to the entire interval decision tree for every binary label word of lengths 2–10. The second verifies the Pascal closed form at 1,023 successive widths.
```js
let tested=0;
for(let n=2;n<=10;n++){
 const F=(1<<n)-1, arcs=[];
 for(let i=0;i<n;i++){let a=0;for(let l=0;l<n-1;l++){a|=1<<((i+l)%n);arcs.push(a);}}
 for(let bits=0;bits<=F;bits++){
  const mem=new Map();
  function dp(S){
   if((S&bits)===0||(S&bits)===S)return 0;
   if(mem.has(S))return mem.get(S);
   let d=n;
   for(const a of arcs){const u=S&a,v=S&~a;if(u&&v)d=Math.min(d,1+Math.max(dp(u),dp(v)));}
   mem.set(S,d);return d;
  }
  let B=0;
  for(let i=0;i<n;i++)B+=((bits>>i)^(bits>>((i+1)%n)))&1;
  const expect=Math.ceil(Math.log2(B+2))-1;
  if(dp(F)!==expect)throw Error(JSON.stringify({n,bits,B,expect}));
  tested++;
 }
}
for(let k=2;k<=1024;k++){
 const N=2*k+1, charged=i=>(i&N)===i;
 const vertices=Array.from({length:N+1},(_,i)=>i);
 const r=vertices.filter(i=>![0,k,k+1,N].includes(i)&&charged(i)).length;
 const pc=k.toString(2).replace(/0/g,"").length;
 if(Math.ceil(Math.log2(Math.max(r,2)+2))-1!==pc)throw Error(k);
}
console.log(tested,"binary labelings and 1023 Pascal sizes verified");
```
