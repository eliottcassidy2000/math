# Collatz route banks: the difference between reading and transporting

This follows the linked [Collatz routing source](https://github.com/anotb/collatz-density/blob/e2506e612ad0d5487cf78c55e98f13b6e1a47a91/additive-routing/collatz-routing.tex#L944-L1039) and [Alpöge reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/UniformTransfer.lean#L24-L66). The following exact bank and collision results are deductions about the Collatz routing model; they neither extend the density bound nor assert an absolute-shtuka construction.

## 1. Exact price for a flat transport bank

Fix a target digit y in {1,2} and k four-letter inverse blocks, each with a specified duration D_i≥18. The minimum number of complete words in a *flat bank* covering every positive starting integer prime to 3, with final digit y, is exactly **2·3^(4k)**. A complete word records the actual inverse letters and trailing doublings, not just the returned labels.

For one block with slots b, the source gives output (2^D x−H_b)/81, where H_b=Σ 3^i 2^(b_i) and D>b_0>b_1>b_2>b_3≥0. Require digit y: 2^D x≡H_b+81y mod 243. As 2 is a unit, a fixed word serves at most one input class; its class is prime to 3. The source proves existence for every unit class when D≥18, including integrality for every positive representative.

For k blocks the composed affine map has the form (2^T x−C)/3^(4k), T=Σ D_i. Thus a fixed word reaching y serves exactly one possible initial class modulo 3^(4k+1), giving the lower bound. For the upper bound route each intermediate block to unit digit 1, and the last to y, choosing each word by the current residue modulo 243. All representatives of an initial class modulo 3^(4k+1) follow the same choice sequence, because each block can lose only four ternary digits. Choosing the corresponding word per class attains the lower bound. The same proof gives a compressed implementation: one table of 162 words per distinct (duration, desired digit) pair suffices, reused with the current address. For constant duration and y=1 there is just one reusable table of 162 words. At two blocks the flat bank already requires 13,122 different words.

## 2. Distinct transports can give identical entire reduced readouts

For fixed D,z,y the source records the affine rule on the residual coordinate, A→2^D A+t_b, where t_b=(2^D z−81y−H_b)/243. At output level n the returned coordinate is reduced modulo 3^(n−1), so two words agree on **every** residual input iff H_b≡H_c modulo 3^(n+4). They agree as integer maps only if H_b=H_c. The latter implies the words coincide: the lowest 2-adic valuation of H_b gives b_3, then subtract 27·2^b_3 and repeat with coefficients 9, 3 and 1. For fixed D all words are distinguished once 3^(n+4)>65(2^(D−4)−1), since the maximum H occurs in the four largest slots and the minimum in the four smallest.

At n=8, D=19, z=209, y=1, the words (18,16,13,1) and (10,3,1,0) have H values 532534 and 1093, with difference 531441=3^12. On input 209 the intermediate odd values are respectively (139,185,493,673109) and (35669,1521877,2029169,1352779), before the terminal doubling in the first word. The actual outputs 1346218 and 1352779 differ by 6561=3^8, so an extra ternary digit distinguishes them. The equality modulo 3^8 holds on every lift of z, not just for 209. A direct enumeration shows D=19 is the least duration giving any fixed-D collision at this precision across all z,y: enumerate all four-tuples, hash by H modulo 3^12, and stop on a repeat. Any repeat belongs to a common unit class for each chosen y, as congruence modulo 3^12 implies congruence modulo 243.

## 3. Read the proof interfaces with their quantifiers attached

The [original Lean transfer](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M00169.lean#L23-L49) forms enlarged data, obtains q from the preliminary estimate, submits numerator/denominator and relation data, obtains p, and invokes terminal transfer. The [reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/UniformTransfer.lean#L24-L66) makes the order visible: **one q before the numerator data, one p after the data, and a condition for every compatible representative**. This edition exposes pointwise transfer as a hypothesis; no translated build is claimed here. For fixed accepted p and the data, q is invertible modulo p^n; the representative condition selects just one residue tuple, although it includes all its integer lifts. That is not a choice of p after seeing each representative, or a map carrying a point across varying p.

The useful boundary is now concrete: Collatz supplies an actual source-dependent affine transport and loses information only on reduction. The preliminary abc interface supplies a quantifier-controlled choice and a lift condition; these alone are not an arithmetic transport between primes. The earlier [Berggren path groupoid](https://github.com/eliottcassidy2000/math/blob/5a066c0f8277b53b464d10d9dc5ae5eed8d1df72/01-canon/theorems/THM-3345-prime-xor-ancestry-path-groupoid-and-source-dependent-berggren-cost.md) similarly distinguishes a direction label from a source-dependent path. The next question for the released comparison is whether the proposed extra transport still exists after demanding a common source, an explicit update word, and compatibility before reduction.

### Minimal replay for the collision

```js
for (let D=4;D<=19;D++) {
  let seen=new Map();
  outer: for(let a=3;a<D;a++)for(let b=2;b<a;b++)
    for(let c=1;c<b;c++)for(let d=0;d<c;d++){
      let H=2**a+3*2**b+9*2**c+27*2**d, r=H%(3**12);
      if(seen.has(r)){if(D!==19)throw Error("smaller duration");
        console.log(D,[a,b,c,d],seen.get(r));break outer;}
      seen.set(r,[a,b,c,d]);
    }
  if(D===19&&seen.size===3876)throw Error("no collision");
}
```
