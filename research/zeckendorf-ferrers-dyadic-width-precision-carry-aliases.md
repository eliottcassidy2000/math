# Dyadic precision of the genuine Zeckendorf widths does not uniformly recover the carry

[The determinant-cover transfer](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) reads three exact carries of a legal support. This note tests the old arithmetic substitute: how much of the two **actual Fibonacci widths** must be retained to reproduce those carries? A fixed number of dyadic digits fails at sufficiently large scale even if the three endpoint bits are supplied. On the twelve available geometric slots the sharp answer is five bits per width.

## The exact arithmetic obstruction and width scales

A legal word on m sites has marked weights F₂,…,F_(m+1). Define n=Σw_j F_(j+2), B=Σw_j F_(j+1) for sites j starting at 0. Type j is j mod 3; let k_i count type i, b_i=k_i mod 2, and q_i=⌊k_i/2⌋. The observer in question retains (n mod 2^r, B mod 2^r, b). The carries it must reconstruct are q, equivalently the three geometric readings 1+q_i+q_j wherever the roots are actually available. At width m>12 this is a symbolic extension of the Ferrers observer, not a claim of more than twelve movable roots in the pinned sextic setup.

Put φ=(1+√5)/2 and α=1/φ. In the [older two-width Ferrers comparison](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md),
```
B−αn lies in (−α², α),    B=⌊α(n+1)⌋.
```
For two different rows with the same dyadic widths let (n−n′,B−B′)=2^r(a,d). Then |d−αa|<2^(−r). Since (d−αa)(d+φa)=d²+ad−a² is a nonzero integer, this gives
```
|n−n′| > (4^r−1)/√5.
```
In particular sufficiently short words are identified even without endpoint parity: a width m collision requires F_(m+2)−1>(4^r−1)/√5. This is a genuine quadratic-dyadic lower scale, not a count of all sequences with the same total number of occupied stripes.

Conversely for every r choose j with 2^r α^j<α² and j=r/log₂φ+O(1). The integer N=2^r F_j has actual companion B(N)=2^r F_(j−1): its error is (−1)^j 2^r α^j, in the required window. Its ordinary Zeckendorf word therefore gives a nonzero width pair divisible by 2^r within m=2r/log₂φ+O(1) sites. Take two copies of this legal word, shifting the second by a multiple of three at least m+1. There is a guard between the copies, and shifting the two widths is an integral Fibonacci matrix, so their sum still vanishes mod 2^r. Every type count is now even. Against the empty word, the observer sees the same zero widths and the same endpoint bits, but the nonzero word has q equal to the original nonzero count vector.

Consequently the first width admitting a carry alias lies between 2r/log₂φ−O(1) and 4r/log₂φ+O(1). The obstruction remains after supplying the endpoint address, including its absolute orientation. This does not assert the constants are optimal.

## Twelve slots: four bits fail, five suffice

The ordinary rows n=49 and n=177 have companions 30 and 110. Their occupied site sets, numbered from zero, are {1,5,7} and {0,2,4,6,10}. Both endpoint bits are (0,0,1); the carry vectors are (0,1,0) and (1,1,0). Their width differences (128,80) are divisible by 16. On the other hand, five bits of both widths separate the carries of all 377 guarded twelve-slot words after supplying b. The following exact enumeration gives necessity and sufficiency for this finite geometric width.

```js
let F=[0,1];while(F.length<14)F.push(F.at(-1)+F.at(-2));
let rows=[];for(let w=0;w<4096;w++)if(!(w&(w<<1))){
  let n=0,B=0,k=[0,0,0];
  for(let j=0;j<12;j++)if(w>>j&1){n+=F[j+2];B+=F[j+1];k[j%3]++}
  rows.push([n,B,k.map(x=>x%2).join(""),k.map(x=>x>>1).join(",")]);
}
for(let r of [4,5]){
  const tab=new Map;let clash=false;
  for(const [n,B,b,q] of rows){let mod=2**r,key=[n%mod,B%mod,b].join("/");
    if(tab.has(key)&&tab.get(key)!==q){clash=true;break}tab.set(key,q);
  }
  if(clash!==(r===4))throw r;
}
console.log(rows.length);
```

[The actual Ferrers stripe fork](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) repaired one live cut with an extra conditional bit. [Covariance order recovery](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/littlewood_zeckendorf_ferrers_covariance_order_recovery_20261212.md) uses named positions rather than compressed widths. The alias above pinpoints why copying finite-width phase data cannot by itself replace the actual integral pairings.
