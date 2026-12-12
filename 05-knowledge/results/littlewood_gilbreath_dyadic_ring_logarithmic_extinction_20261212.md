# Dyadic Gilbreath rings: logarithmic alphabet bound and exact extinction at caps 4–6

2026-12-12. Following [Euclid's exact quaternary ring law](https://github.com/eliottcassidy2000/math/blob/b3973b303feae2a3a99054d3898c1b4aa351e25e/05-knowledge/results/euclid_gilbreath_quaternary_circular_exact_transient_and_track_20261212.md), consider cyclic absolute differences T(x)_i=|x_i−x_(i+1)| on n=2^k sites, k≥1. All values are nonnegative integers. If the initial maximum is at most M≥1, the tape reaches zero within
```
(n−1) floor(log2(M+1)) + 1
```
updates. For n≥4 this is sharp for every cap M in {4,5,6}: the maximum is exactly 2n−1, witnessed by (4,2,1,0,…,0). This is a ring theorem and does not assert anything about prime inputs or non-dyadic rings.

## Halve the cap in n−1 updates

Write E(M) for the maximum zero time at cap M, setting E(0)=0. Put d=n−1. Binary parity evolves by I+S with S cyclic. In characteristic two, (I+S)^d=I+S+⋯+S^d, so parity is constant at time d. Also (I+S)^n=0.

If the initial tape uses only 0 and M, scale by M and apply the binary nilpotence bound n. Otherwise it contains an interior value. The [maximum-symbol erosion lemma](https://github.com/eliottcassidy2000/math/blob/2ef6e832da4a926460f2ed9306d727a19180a491/05-knowledge/results/littlewood_gilbreath_pascal_spike_dyadic_transient_20261212.md) says that a length-n consecutive ancestry window can yield M only if every entry in it is 0 or M. Each window at time d wraps through the entire initial tape, so now every entry is at most M−1.

Write that snapshot as 2y+p, with the common parity p∈{0,1}. For all s≥1, the next trajectory is exactly 2T^s(y), since subtracting equal offsets cancels them on the first step. The cap of y is at most floor((M−1)/2). Thus
```
E(M) ≤ max(n, d + max(1,E(floor((M−1)/2)))).
```
Induction gives the stated bound: floor((M−1)/2)+1=floor((M+1)/2), so the positive scale counter floor(log2(M+1)) drops by one at each stage. In particular all these dyadic rings become zero.

## Sharp witness (4,2,1,0,…,0)

In a frame moving one site left at each update, the local rule reads |y_(i−1)−y_i|, indices cyclic. The first three entries remain (4,2,1) through time n−3; the remaining entries stay binary. The first positive signal from site 2 reaches the final site at time n−3: before then the reachable region advances at most one site per step, and the leading bit is 1 at each step. Thus the entry at site 0 first changes at time n−2 and becomes 3. Sites 1,2 still have 2,1 then, and the tail is binary.

The time n−2 parity is alternating: the initial parity is a single bit, and in the moving frame the binary rule is I plus the opposite cyclic shift, whose power n−2 sums exactly the even shifts. The final site's parity is therefore opposite to site 0's odd parity. Being binary, the final site is zero. Hence one more step leaves site 0 at 3, makes sites 1,2 equal to 1, and leaves the tail binary. Since parity at time d is uniformly odd, the resulting moving-frame row is (3,1,…,1).

Subtract its common offset 1 and divide by 2. This gives a single binary impulse, of exact zero time n: its time n−1 row is all ones, and its next row is zero. The original tape therefore stops after (n−1)+n=2n−1. This hits the logarithmic upper bound when M=4, 5, or 6. The quaternary cap M=3 has the sharper separate bound 2n−2 from Euclid.

## Replay

Checks 554,717 initial tapes and the explicit witness and intermediate row at seven dyadic widths through 256.

```js
const tick=x=>x.map((a,i)=>Math.abs(a-x[(i+1)%x.length]));
const ok=(p,m)=>{if(!p)throw Error(m)};
function stop(x,bound){
  let t=0;
  while(x.some(Boolean)){
    x=tick(x);
    ok(++t<=bound,"bound");
  }
  return t;
}
let tapes=0,witnesses=0;
for(const [n,cap] of [[2,18],[4,12],[8,4]])for(let M=1;M<=cap;M++){
  let max=0;
  for(let k=0;k<(M+1)**n;k++){
    let q=k,x=[];
    for(let i=0;i<n;i++){x.push(q%(M+1));q=Math.floor(q/(M+1))}
    max=Math.max(max,stop(x,(n-1)*Math.floor(Math.log2(M+1))+1));
    tapes++;
  }
  if(n>=4&&M>=4&&M<=6)ok(max===2*n-1,"not sharp");
}
for(let n=4;n<=256;n*=2){
  let x=[4,2,1,...Array(n-3).fill(0)];
  ok(stop(x,2*n-1)===2*n-1,"witness");
  for(let t=0;t<n-1;t++)x=tick(x);
  ok(x[1]===3&&x.every((a,i)=>a===(i===1?3:1)),"profile");
  witnesses++;
}
console.log({tapes,witnesses});
```
