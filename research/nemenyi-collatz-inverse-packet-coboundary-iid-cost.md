# A two-shore coboundary gives iid optimal Collatz inverse-packet costs

2026-12-22. Exact finite-register transport theorem; no Collatz descent conclusion.

Extend [the shortest odd-table compiler](https://github.com/eliottcassidy2000/math/blob/b275b5003c2d50873a15c191f99d664b926b1713/research/euler-collatz-odd-table-shortest-common-prefix.md). Let y be a positive 3-adic unit; a positive inverse cost a sends y to (2^a y-1)/3 when this is integral. We insist the final state after h inverses is a unit. The legal fixed-h packet depends only on y mod 3^(h+1). Higher digits are unconstrained, and the map on each legal cylinder is bijective onto one terminal unit cylinder. A shared prefix for multiple endpoints congruent mod 3^(h+1) is legal simultaneously. The same proof works on the minus rail after negating residues.

## Correct the cost by one bit

Let u(y)=1 if y=1 mod 3 and 0 if y=2 mod 3. Minimize

    W_h(y)=min_word [L+u(z)-u(y)]

where z is the reverse packet's terminal unit and L its total shortcut cost. **W_h(y)=W_h(2y)** for y=1 mod 3. Every first reverse exponent at y is positive even, so subtracting one gives a legal positive odd first exponent at 2y, with *exactly the same* next state and every remaining letter unchanged. This is a bijection, and cancels the change of u. Doubling bijects the two residue shores. Thus the entire distribution, not merely mean or maximum, of W_h is the same on each shore.

The following all-order consequences concern h-digit packets with one extra digit for the terminal unit:
1. Take independent uniform higher ternary digits above a known initial residue mod 3 (Haar cylinder law). A deterministic policy reading only the current h+1 digits and prior packet history selects any legal h-odd packet. On each such cylinder its map is a bijection onto the output cylinder mod 3: the affine coefficient after division by 3^h is the 3-adic unit 2^L. Consequently higher digits of z are uniform and independent of the revealed past conditional on the terminal residue. Since W_h has the same distribution on both shores, the sequence of W_h values is iid, for EVERY such policy.
2. The corrected total cost is at least the sum of these iid values, since each packet costs at least the minimum. Choosing a minimizing word (deterministic tie-breaking) attains equality. The actual total shortcut cost differs from the corrected sum by u(initial)-u(final), of absolute value at most one. This gives stochastic optimality of corrected cost among fixed-h packet-local policies, not just average-optimality, without any assumption of independent arithmetic orbits.
3. The usual law of large numbers, and exact finite convolution, apply. This is a Haar address statement, equally a finite uniform residue statement modulo 3^(rh+1) for r packets. It is not a probability assertion about the orbit of one fixed positive integer, and does not cover policies allowed to look arbitrarily far ahead in the same address.

## Exact sixteen-inverse law

Initialize the reverse sweep with terminal costs [infinity,1,0] at mod 3; subtract u at the initial state. The resulting maximum corrected costs at h=1,...,16 are

    4, 7, 9, 12, 14, 16, 18, 20, 23, 25, 27, 29, 31, 33, 34, 36

This gives L <= (9/4)H+4 for every H common inverses, by concatenating 16-packets and a remainder of at most fifteen. The remainder maximum of W_j-(9/4)j is 3, plus one for the telescope. If the last unit is not required, choose a lifted final address for one endpoint and allow its companions to be nonunits only at the last boundary. This is a short uniform certificate, not the best known worst-case rate: [the deeper ten-digit min-plus potential](https://github.com/eliottcassidy2000/math/commit/e27603ae2a0bbaca91170fcd24fd2922d57d7fbc) gives 11/5.

The new strength is the **exact iid cost law**, of a 16-inverse packet, over 3^16 = 43046721 addresses on each initial shore. Histogram (cost,count):

    16:1, 17:16, 18:120, 19:696, 20:3165, 21:12133, 22:40362, 23:119296, 24:316550, 25:757754, 26:1631904, 27:3129945, 28:5231263, 29:7369518, 30:8391390, 31:7444781, 32:5070196, 33:2616983, 34:824095, 35:85443, 36:1110

Sum=1279822309, squared sum=38236676137. Therefore expectation = 1279822309/43046721 = 29.731005736766804, or 1.8581878585479252 steps per odd inverse; variance 4.327198953872994. For r packets the corrected total has generating polynomial

    (sum_k count[k] t^k / 3^16)^r.

In particular the local compiler uses at most (2+epsilon) shortcut steps per odd inverse with exponentially high cylinder probability. It also has an exact asymptotic cost/h=1.8581878585..., well above the critical slope log2(3). For the best packet-local policy, the rate function is the Legendre transform of the finite log generating polynomial. Numerical tilts give large-deviation exponents per packet about 0.69486822 at corrected cost 32, and 1.78469283 at cost 16 log2(3) (per odd inverse 0.04342926 and 0.11154330 respectively). The bounded endpoint correction does not change these rates. These numerical exponents are evaluations of the finite polynomial, not certified decimal interval bounds. This refines the cost distribution but does not exclude nonlocal strategies or certify internal first-hit conditions. Compare [the paired height ordering](https://github.com/eliottcassidy2000/math/blob/7c7a409a00c1243e88ebd71f8f68bab943dd6af3/research/erdos-collatz-paired-odd-table-shortest-transport-minimum-physical-height.md): minimizing length minimizes larger physical predecessor for a distinct pair at fixed odd count, and a named carry resolves ties. The one-bit potential is not a replacement for that carry or the ballot filter.

Replay (JS, exact integer arithmetic throughout the census):

```js
let old=new Uint8Array([255,1,0]),maxima=[];
for(let h=1;h<=16;h++){
 let m=3**(h+1),p=2*m/3,arr=new Uint8Array(m);arr.fill(255);
 let y=1,best=Infinity,C=[[],Array(80).fill(0),Array(80).fill(0)];
 for(let j=2*p;j>=0;j--){
  if(j<p){let d=best-j;if(d>254)throw Error("infinite");
   arr[y]=d;let k=y%3;C[k][d-(k===1?1:0)]++;}
  if(j%2===0){let a=old[(y-1)/3];if(a!==255)best=Math.min(best,j+a);}
  y=(y+(y&1)*m)/2;
 }
 if(C[1].some((x,i)=>x!==C[2][i]))throw Error("shore mismatch");
 maxima.push(C[1].findLastIndex(x=>x));
 if(h===16){
  if(C[1].reduce((v,x)=>v+x,0)!==43046721)throw Error("count");
  if(C[1].reduce((v,x,i)=>v+x*i,0)!==1279822309)throw Error("sum");
  if(C[1].reduce((v,x,i)=>v+x*i*i,0)!==38236676137)throw Error("square sum");
  console.log(C[1]);
 }
 old=arr;
}
if(maxima.join()!=="4,7,9,12,14,16,18,20,23,25,27,29,31,33,34,36")throw Error("maxima");
```

## Archive dictionary
* [March tournament Cayley boost trichotomy](https://github.com/eliottcassidy2000/math/commit/466a94ee5695d71cf37037a082cc48d17278997f): the 9/4 reappearance is numerical here; the actual structural link is quotienting a two-sided reciprocal state by a marked change of shore. The Collatz rate is not a spectral identity.
* [July vanishing-charge atom localisation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): renewal composition is legitimate only after the boundary state has been handled. Here the cylinder bijection and coboundary give literal independence; the moment atom problem does not follow from it.
* [89-cell Zeckendorf triangle and tournament carry machine](https://github.com/eliottcassidy2000/math/commit/9b01bc928bb951c860c36c16c551c8af6104422a): the cut's named state is the interface that makes a child continuation valid. For inverse packets the only needed interface for the law is the final unit bit, and exact cancellation of that bit creates a scalar convolution instead of a two-by-two transfer. General finite-state machines need not admit such a cancellation.
