# Sharp uniform slot overhead for pairwise-coprime odd return boards

The [exact bad-prime kernel](https://github.com/eliottcassidy2000/math/blob/1bec79ec78c4ecbd60654ef87cac5f6d7e000b19/research/ramanujan_project11_odd_return_boards_exact_bad_prime_kernel_20261215.md) makes an optimization possible: distribute the residual pivot read over many small coprime boards instead of using two nearly full fallback boards. Measuring original slots by the sum of the board degrees, the **minimum** budget for uniformly recovering \(s\) coefficients at every prime and depth is
\[
 s+(1+o(1))\sqrt{s\log s}\qquad(s\to\infty)
\]
among banks of pairwise-coprime odd board sizes. The theorem prices a read of the chosen residual pivot, not the existence of a shorter admitted pivot.

## Exact capacity and lower bound

Let \(P_N=1+z+\cdots+z^{N-1}\) for odd \(N\ge3\), and let \(U(N)=\max_{p\mid N}p^{v_p(N)}\) be its largest prime-power divisor in the sense of a single prime's full block. A board stores \(N-1\) original coefficients; in characteristic \(p\) a powered read at depth \(m\ge1\) retains \(N/p^{\min(m,v_p(N))}\) independent coefficients if \(p\mid N\), and \(N-1\) otherwise. In a pairwise-coprime bank only one board can lose rank at any prime; its kernel is coprime to those of the rest. Hence write
\[
 S=\sum_N(N-1),\qquad L=\max_N (N-1-N/U(N)).
\]
The worst-prime, worst-depth capacity is exactly \(S-L\), with no erasure assumption on the good part of the bad board. A bank works iff \(S-L\ge s\).

For a lower bound at loss \(L\), every \(N\) satisfies \(N\le 3(L+1)/2\), since \(U(N)\ge3\). Prime board sizes satisfy \(N\le L+2\). Every composite board uses a prime at most \(\sqrt{3(L+1)/2}\), distinct across those boards. Thus the sum of the original slots on composite boards is \(O(L^{3/2})\), even using the trivial bound on the number of small primes. By the prime number theorem, prime boards contribute at most
\[
 \sum_{\substack{p\le L+2\\p\text{ odd}}}(p-1)
  =(1+o(1))\frac{L^2}{2\log L}.
\]
For \(s\to\infty\) this forces \(L\to\infty\) and \(L\ge(1-o(1))\sqrt{s\log s}\), by inverting the increasing expression \(L^2/(2\log L)\). So \(S\ge s+(1-o(1))\sqrt{s\log s}\).

## Matching construction with prime boards

Let \(y\) be the smallest odd prime for which \(U_y=\sum_{3\le p\le y}(p-1)\ge s+y-2\), with only prime summands. Partial summation of the prime number theorem, or comparison at \((1\pm\varepsilon)\sqrt{s\log s}\), gives \(y=(1+o(1))\sqrt{s\log s}\). Each prime board up to \(y\) has loss at most \(y-2\). We need a subset, rather than necessarily paying for every board up to \(y\).

The weights \((p-1)/2\) for successive odd primes through \(y\) form a complete finite sequence: the first is \(1\), and by Bertrand the next weight is at most twice the previous one. Inductively it is therefore at most one plus the sum of all preceding weights, which makes the subset sums fill the whole integer interval between zero and their total. Choose total original slots to be the smallest even integer \(\ge s+y-2\). It is at most \(U_y\), hence attainable, and the bank has capacity at least \(s\). Its storage is at most \(s+y-1\), proving the asymptotic with leading constant \(1\) on the overhead.

## Finite check at 37 coefficients

Boards \(7,9,11,13,17\) give \(S=52,L=15\), so the worst capacity is 37. This improves the illustrative 33 and 35 pair (66 slots) when bank size is unrestricted. The 52-slot result is optimal within the pairwise-coprime odd class: an improvement has \(S\le50\) (even), thus \(L\le13\) and all \(N\le21\). The following exhaustive check excludes those boards.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function maxPower(n){
 let r=1;for(let p=2;p<=n;p++)if(n%p===0){
   let u=1;while(n%p===0){n/=p;u*=p;}r=Math.max(r,u);
 } return r;
}
let checks=0;
function visit(n,S,L,B){
 checks++;
 if(S-L>=37)throw Error(B.join(","));
 for(let a=n;a<=21&&S+a-1<=50;a+=2){
  if(B.some(b=>gcd(a,b)!==1))continue;
  const C=Math.max(L,a-1-a/maxPower(a));
  if(C<=13)visit(a+2,S+a-1,C,[...B,a]);
 }
}
visit(3,0,0,[]);
console.log(checks);
```

This minimizes the original-coefficient slots in the specified board family. It does not price the coding and storage needed for a general family of overlapping moduli, a shared arithmetic height, or a common integral Project 11 witness.
