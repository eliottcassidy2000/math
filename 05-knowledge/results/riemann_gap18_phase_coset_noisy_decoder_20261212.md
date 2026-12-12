# An exact noisy decoder for the last gap-18 phase bit

The [four-row phase board](https://github.com/eliottcassidy2000/math/commit/9840a2a4a290073a032755fbd5b05416d72e6123) has 32 columns. Its last nonlocal linear checks cost 32 cells, but the whole board can be read more reliably than any one such check. Here is the exact optimal probability of identifying the order-93 coset inside order 94 under independent bit noise. This is a linear-board experiment with a specified prior, not a probability model of actual prime gaps or of the unsigned height-six comparison carry.

Write 4m for the number of columns (m=8 in that board). Let a phase be uniform in the order-94 model, so the two cosets of the order-93 submodel have equal prior. Flip each observed cell independently with probability ε∈[0,1/2]. Put q=2ε(1−ε) and h=(1−q)²+q². Then the best possible success probability is
```
     1/2 + (1/2)(1−2q)^(2m) (2−h^m)^2.
```
For m=8 and ε=1%, this is about **92.35%**, versus **76.19%** for a single minimum check. Full-board data improve the advantage over chance by at most a factor of four, not its decay exponent at fixed ε and large m.

## Why the board is two independent repeated parity reads

Each clean column has even parity. Let p be its parity on rows 0,2; the parity on rows 1,3 is also p. The uniform model gives independent gauge choices within the two pairs conditional on p, so the two noisy pair parities are sufficient statistics for the column. They are independent BSC(q) reads of p. They agree with probability h, independently of p. Disagreement gives no information; agreement reports a bit of posterior reliability ρ=(1−2q)/h, where reliability means the absolute posterior bias for a fair bit.

Let s_r be the parity of the p's in column class r mod 4. The [phase equations](https://github.com/eliottcassidy2000/math/commit/9840a2a4a290073a032755fbd5b05416d72e6123) say order 94 has s₀=s₂=B₀, s₁=s₃=B₁, and order 93 additionally has B₀=B₁. In any one class, the p's are uniform subject only to its class parity. Therefore a single uninformative column erases the class parity completely. Otherwise the parity of the m agreeing bits reads it with reliability ρ^m. For each class the usable-read probability is H=h^m and the bit reliability conditioned on that is R=ρ^m.

Each fair bit B₀ or B₁ has two independent class reads. With one usable class its reliability is R; with two, the optimal average reliability is also R, since these are equal-reliability reads and disagreement is a tie. With neither it is zero. The mean reliability of either bit is thus R(2H−H²). The optimal decision of the target parity B₀+B₁ uses the product of the two posterior biases; the two underlying bits and their noise are independent. Its mean absolute bias is [R(2H−H²)]², giving the formula. For comparison a fixed minimum test uses one opposite pair per column in two classes, so its reliability is (1−2q)^(2m).

## Erasures and worst-case distance

For independent **known erasures** with probability η per cell and no flips, a column is informative iff one of its opposite pairs is intact. Its informative probability is a=1−[1−(1−η)²]². Thus the same calculation gives success 1/2+(1/2)(2a^m−a^(2m))².

For adversarial errors the two cosets have point-to-point minimum Hamming distance **four**, even though the first nonlocal dual check has weight 32. To change coset, one of the two repeated parity bits must flip in both its classes. In each affected class an even column must change both opposite-pair parities and thus at least two cells. Flipping two cells in one such column in each class attains distance four. Consequently the bit is determined under one wrong cell or under three known erasures, and not always under two wrong cells or four known erasures. This separates locality of a dual read from separation of the two allowed phase sets.

## Archive connections

- [Fixed parity resets for additive elementary rules](https://github.com/eliottcassidy2000/math/commit/b4ed9550149994609d9f6ec5a57669c2b0fdb019) distinguish arbitrary physical probe masks from a polynomial statistic. Here the pair parities are the exact sufficient statistics before decoding a longer flag.
- [Ferrers adaptive covariance benchmark](https://github.com/eliottcassidy2000/math/commit/d1389f9e71d9309efa3fbc698819647d601377a0) separates the best decision allowed by a full marked read from an entrywise restriction; the one-check and full-board probabilities here are likewise different optima.
- [Two-color Kneser tree law](https://github.com/eliottcassidy2000/math/commit/ce0a1a40bd74e82bb0f547ebbbe0328f8c82e9f3) obtains independent finite factors from coupled raw marks. The four class channels here factor conditionally on two bits, not at the level of the original 128 cells.

## Exact replay

Enumerates local pair-parity outputs for four class lengths and four rational channels, testing the absolute likelihood sums for one class and for its double read. The final parity product then follows by independence.
```js
function check(m,qden,qnum){
 const D=BigInt(qden),q=BigInt(qnum),g=D-q,h=g*g+q*q,b=g*g-q*q;
 const A=[];
 for(let code=0;code<4**m;code++){
  const a=[0n,0n];
  for(let x=0;x<2**m;x++){
   let z=1n,par=0;
   for(let j=0;j<m;j++){
    const bit=x>>j&1,y=code>>(2*j)&3;par^=bit;
    z*=((y&1)===bit?g:q)*((y>>1)===bit?g:q);
   }
   a[par]+=z;
  }
  A.push(a);
 }
 let z=0n,single=0n;
 const abs=x=>x<0n?-x:x;
 for(const a of A){
  single+=abs(a[0]-a[1]);
  for(const c of A)z+=abs(a[0]*c[0]-a[1]*c[1]);
 }
 const w=BigInt(m),norm=2n**BigInt(m-1)*D**(2n*w);
 if(single*D**(2n*w)!==2n*norm*b**w)throw Error("class channel");
 const u=b**w*(2n*D**(2n*w)-h**w);
 if(z*D**(4n*w)!==2n*norm*norm*u)throw Error("pair channel");
}
for(let m=1;m<=4;m++)for(const [d,q] of [[5,1],[7,3],[2,1],[3,0]])check(m,d,q);
```
