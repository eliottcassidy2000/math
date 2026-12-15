# Overlapping odd-board sizes do not improve the leading read budget

The [pairwise-coprime board optimum](https://github.com/eliottcassidy2000/math/blob/e3e5b717f124a70f51a89b8e97d223452d1b66f9/research/weil_odd_powered_boards_sharp_uniform_slot_overhead.md) uses \(s+(1+o(1))\sqrt{s\log s}\) original slots to read every residual polynomial with \(s\) coefficients, uniformly over all source primes and powering depths. This asymptotic is sharp **even allowing arbitrary overlaps and repetitions among the odd board sizes**. The exact 52-slot optimum for \(s=37\) is unchanged as well.

## Charge the redundant capacity to the appropriate characteristic

For a bank of odd board sizes \(N\ge3\), write \(S=\sum(N-1)\) for its original slot count and \(R=S-s\) for its redundancy. Assume the bank recovers all \(s\) coefficients at every prime and depth. For a fixed prime \(p\), take depth large enough to remove the whole \(p\)-power part of every board size. By [the bad-prime kernel formula](https://github.com/eliottcassidy2000/math/blob/1bec79ec78c4ecbd60654ef87cac5f6d7e000b19/research/ramanujan_project11_odd_return_boards_exact_bad_prime_kernel_20261215.md), a board divisible by \(p\) then leaves only \(N/p^{v_p(N)}\) dimensions. The sum of the single-board capacities bounds the joint rank from above even when their kernels overlap. Consequently at each \(p\),
\[
 \sum_{N:\ p\mid N} (N-1-N/p^{v_p(N)})\le R .
\]
In particular every board satisfies \(N\le3(R+1)/2\), since any one of its prime divisors is at least 3.

Assign each composite board to one prime divisor \(p\le\sqrt{3(R+1)/2}\). Each board's summand in that characteristic is at least \((N-1)/2\). Thus the total original slots of composite boards assigned to *one* such prime is at most \(2R\), whether or not their sizes overlap. Summing over these small primes, even the trivial bound on their number gives \(O((R+1)^{3/2})\) slots from composite boards.

A prime-size board \(N\) must have \(N\le R+2\), since its bad-prime loss is \(N-2\). The sum from *distinct* prime sizes is at most \(\sum_{3\le p\le R+2}(p-1)\). Extra copies of the same size do not add rank at any prime or depth, so the total excess slots from repeat prime boards is at most \(R\). Therefore
\[
 S\le \sum_{3\le p\le R+2}(p-1)+O((R+1)^{3/2})
    =(1+o(1))\frac{R^2}{2\log R}.
\]
The last sum is over primes and uses partial summation of the prime number theorem. Since \(S\ge s\), this forces \(R\ge(1-o(1))\sqrt{s\log s}\). The pairwise-coprime construction already attains the matching upper estimate. The proof charges overlapping composite boards to their *shared* bad characteristic; it does not count them as independent erasures.

## All odd banks at \(s=37\)

A better bank than the known 52-slot witness would have \(S\le50\), since every board contributes an even number of slots. Then \(R\le13\) and \(N\le21\). Repeated sizes can be deleted. At any prime \(p\) large depth makes the bad-board kernel \(z^{N/p^{v_p(N)}}-1\), whose roots are simple. Good boards contribute \(P_N\), also with simple roots. Hence joint capacity is the sum of \(\varphi(d)\) over distinct root orders \(d\), with \(d=1\) included exactly when a bad board is present. For the good-characteristic case \(p=2\) no board is bad. For the other cases it suffices to check primes \(\le21\). The maximum guaranteed rank with \(S\le50\) is **35** (attained by \(3,5,7,11,13,17\)). Thus the 52-slot witness \(7,9,11,13,17\) for rank 37 is also optimal in the enlarged class.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length;
const Q=[2,3,5,7,11,13,17,19];
function rank(B,p){
 const orders=new Set();
 for(let x of B){
  const bad=x%p===0;while(x%p===0)x/=p;
  for(let d=bad?1:2;d<=x;d++)if(x%d===0)orders.add(d);
 }
 return [...orders].reduce((s,d)=>s+phi(d),0);
}
let best=0;
for(let mask=1;mask<1<<10;mask++){
 const B=Array.from({length:10},(_,i)=>3+2*i).filter((_,i)=>mask>>i&1);
 if(B.reduce((s,n)=>s+n-1,0)<=50)best=Math.max(best,Math.min(...Q.map(p=>rank(B,p))));
}
if(best!==35 || Math.min(...[...Q,23].map(p=>rank([7,9,11,13,17],p)))!==37)throw Error(best);
```

This is an observation format: it recovers the polynomial already presented in the capped Project 11 packet. It does not produce or bound a common upstream arithmetic witness. In particular the rare pivot choices and the prime-tie frequency problem are not inferred from this board optimization.
