# Rule 150's moving three-word language is aperiodic

[Rule 90's support languages are exactly periodic](https://github.com/eliottcassidy2000/abstract-structures/blob/1f6505e0aea578e1b7a5e6b3996efaa53176d394/abstract-concepts/rule90-periodic-spatial-language-and-pascal-count-law.md), while [Rule 150 has a finite universal first-appearance cutoff](https://github.com/eliottcassidy2000/math/blob/7504782f9f361be8121c84016bd976502709526e/research/affine-eca-universal-moving-window-cutoff.md). The cutoff does not upgrade to language periodicity: already for the Rule 150 singleton and three-cell windows, the list of words that occur somewhere is aperiodic.

Let g(t)=v₂(t+1) mod 2. Here is the complete language of each infinite zero-padded row:

| Word | Occurs exactly when |
|---|---|
|000, 001, 100|Always|
|011, 110|t odd|
|111|g(t)=1|
|010|g(t)=0|
|101|t≡2 mod 4 or t≡3,5,7 mod 8|

Thus length three is the first nonperiodic moving language (the length-two language depends only on time parity). The existence of 111 **anywhere** equals the single stationary bit at site 1; the latter was computed as g(t) by [Euclid's fixed-seed decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md). This is exact, not a density approximation.

## Two interleavings

Use translated support polynomial (1+X+X²)^t, so the left extreme is site zero. For the row t=h write the doubly padded bits a_i. The 2h row reads (a_i,0). Multiplication of the doubled row by 1+X+X² yields the even bits a_i XOR a_(i−1) and odd bits a_i: translating by one, then indexing the even bits as a_i, gives (a_i,a_i XOR a_(i+1)). Spatial occurrence and multiplicity are shift invariant.

For odd rows, the two kinds of three-cell window are

    (a, a XOR b, b),
    (a XOR b, b, b XOR c).

The first kind never produces 010 or 111. The second produces 111 precisely from input 010, and produces 010 precisely from input 111. For even rows, no 111 is possible and 010 occurs once for each old one. Thus the two indicators are complementary at all times, and the indicator of 111 obeys f(2h)=0 and f(2h+1)=1−f(h), which is the valuation clock above. A period p eventually would fail at t=2^k−1 for k>v₂(p) of the opposite parity, since v₂(t+p+1)=v₂(p). The odd row has an adjacent 11 at each extreme (multiply the doubled polynomial and inspect its initial two coefficients). Its 101 occurs precisely if the old row has 11 or 101, from the two displayed triples; the even row has 101 precisely if the old row has 11. This gives the stated congruences. The padded boundary supplies 001 and 100 in all rows, and 011 and 110 in every odd row. Length two depends only on adjacency.

## Counting the trigger, not just finding it

Write W(t) for the number of ones of the singleton and C(t) for the number of 111 words. Counting the unique contributing phase gives

    C(2h)=0,
    C(4h+1)=W(h),
    C(4h+3)=C(h).

So strip all terminal base-four 3s. A new terminal digit 0 or 2 gives zero; digit 1 gives the weight at the quotient. The one-run block product for W from the [additive run budget](https://github.com/eliottcassidy2000/math/blob/d2a512206cd54726ea786747bc79a39edd966225/research/gauss-additive-fixed-seed-run-budget-binary-clock.md) computes it without evolving the space-time cone. The trigger occupies a third of the times. This echoes the [Rule 150 joint replay bound](https://github.com/eliottcassidy2000/abstract-structures/blob/14e427d9cf842fb598baf9584f15da2234181d89/abstract-concepts/gauss-rule150-common-window-linear-replay-horizon.md): preserving existence within a finite replay is weaker than temporal periodicity. None of these additive statements addresses the nonlinear Rule 30 center.

## Replay

~~~js
let x=1n, N=4096, C=[], W=[];
function g(t){let c=0;while(t&1){c^=1;t>>=1;}return c;}
for(let t=0;t<N;t++){
 const s=x.toString(2).split("").reverse().join("");
 const a="000"+s+"000", counts=Array(8).fill(0);
 for(let i=0;i+2<a.length;i++)counts[parseInt(a.slice(i,i+3),2)]++;
 const h=t>>2, want=t%4===1?W[h]:t%4===3?C[h]:0;
 const expect=[true,true,!g(t),!!(t&1),true,t%2===0?!!(t&2):t%8!==1,!!(t&1),!!g(t)];
 const near=Number((x>>BigInt(t+1))&1n);
 if(expect.some((b,i)=>b!==!!counts[i])||counts[7]!==want||near!==g(t))throw Error([t,counts]);
 C.push(counts[7]);W.push(s.replace(/0/g,"").length);
 x^=(x<<1n)^(x<<2n);
}
console.log(N);
~~~
