# A conservation ceiling for signed Gilbreath precision, attained at widths 16, 32 and 64

**Result.** In a strict fixed-sign half-gap chamber of width \(n\ge2\), no fixed-span readout can recover the apex uniformly modulo \(QM\) from odd addresses modulo \(2M\) unless \(Q\mid n\). If \(n\) is not a power of 2, no strict chamber gets even a single extra binary bit this way. At widths 16, 32 and 64 there are strict chambers attaining the ceiling \(Q=n\), so the exact number of free binary bits there can be 4, 5 and 6, respectively. This extends [the older signed stencil result and width-8 witness](https://github.com/eliottcassidy2000/math/blob/1af7f4b67bef1180963987a7d97f0211b7bd4256/research/gilbreath-signed-rule90-second-bit-gate-transport.md).

These are strict chambers for arbitrary odd integer labels, not a claim that any listed chamber occurs at consecutive primes. This is also not the free-sign observer: [sign reversals can create new half-residue carries](https://github.com/eliottcassidy2000/math/blob/79108dcbc0ac1a06c621083663aa819fad57cc76/research/gilbreath-rule90-half-residue-gate-carry.md).

## Conservation and exactness

Write \(c=(c_0,\ldots,c_{n-1})\) for the integer coefficient vector of the apex as a linear function of the half-gaps inside a strict sign chamber. The apex of a constant vector is zero already at the first difference layer (with any frozen signs), so \(\sum_i c_i=0\) exactly. Each outermost coefficient is \(\pm1\), since exactly one path reaches the extreme input. Equal span makes a lift of the half-gaps take the form \(M u\) with \(\sum_i u_i=0\). The apex is unchanged modulo \(QM\) precisely when \(c\) is constant modulo \(Q\): sufficiency is immediate, and necessity follows by testing the elementary transfers \(u=e_i-e_j\). Every such transfer is realizable between bona fide odd integer label sequences with the same span and same residues modulo \(2M\): scale an integer point in the chamber until the margins and positivity absorb the perturbation. If all \(c_i\equiv c_0\bmod Q\), summing yields \(0\equiv n c_0\); the unit endpoint forces \(Q\mid n\). This applies to any frozen signed difference circuit with an annihilated constant mode and a unit extreme column.

Modulo two the signs disappear, so \(c_i\equiv\binom{n-1}{i}\). All those coefficients are odd iff \(n-1\) has no missing bit below its highest one: multiply the binary factors of \((1+X)^{n-1}\). That proves the nondyadic obstruction.

## Construct, then realize

Work *backwards* from a desired coefficient vector \(v\) modulo \(n\), initially the all-one vector. The coefficient vector at the next shorter layer must be a choice of signs on the negative prefix sums \(w_j=-\sum_{i=0}^j v_i\). This comes from transposing the signed first-difference operator. Keep sign choices for which the shorter vector again has zero sum (except that the last length-one vector must be a unit). The passing masks below are certificates; a residue dynamic program on the signed prefix sums prunes the search.

Every such sign chart is realizable. Start with a positive apex; when undoing a dimension, integrate the prescribed signed increments and translate the reconstructed row so its minimum is 1. The offsets chosen at each layer disappear from its own differences. Thus all the signs are strict, and the certificate does not rely on a chamber-feasibility heuristic.

At width 16 one half-gap row is
\[
(1,810,1842,2650,1616,2307,2308,2310,3345,6899,15249,32240,64636,124243,231042,417093).
\]
Its coefficient vector is \((-1,-1,-1,15,-17,63,-273,639,-945,1039,-897,559,-225,47,-1,-1)\), which is constant mod 16. The masks encode the two larger witnesses far more compactly than the half-gaps.

## Exact replay (JavaScript, integer arithmetic)

```js
const masks = {
  "16": "000100000000000/01011000000000/0000100000000/000000000000/00000000000/0110000000/001000001/01001000/0011111/000100/01000/0100/011/00/0",
  "32": "1010111000011101000110001100001/111110101000010001011100101101/10111010011011010111111100110/1110000100100101101101000001/101011011011101010011100011/11100111110101001100100000/1111110000000011001010001/110100000100001010000000/11110110100111110100000/1010011111111011010011/101100110101001001011/11001001110011001100/1010100010010000011/111110101100100010/11001111010010110/1111010000000111/110000010000001/11011011001000/1110101011010/101010111100/10110101011/1011011010/110000001/10010101/1001011/101011/11101/1001/111/11/1",
  "64": "101011100001110011100111000010010101111010111010010000100000010/10100011101010011111010100011011110110001010111101110101110010/1011000110011101101101011111100101111011000111011111100000101/100100011101011110011100111010110110010110100111010011011110/10110111100011000011000111001111011000100111111000000100100/1000111000001011111001011010101010011000111101010010111100/101001101110010110100111110100110001110010010101111100011/11101100000110001111100010100101001011110010000101011000/1000100110100001011100010011010101011000010100000111100/111101110010111101101100100000101111101101011100000110/10001010001100110110111111110100101101011001011100000/1100111111101101111011101100100111111000000100000011/101101110011101010011010111110000110000011111111100/11001100110100110100000000101111101001000100111111/1101111100111010101010000111110010100101001111110/110110110010011011100001001111101111001100111101/11001111010110010111100100000100000100010000110/1010100011100101011101100011110001001100011000/101111111000010101100001000100010100001000101/11010011010001000100000111010111000011000001/1011001111111010000110110011101010100001011/100011010010011010000110000011000000111101/10000110110000111101101111111101001011011/1011111101000100010001010111001000111101/100100100101001110001001000001010100010/11100011100100010010100111010011000010/1101000001100101000101000010010111100/110101000011010010000010111101100101/11101001111111100100010110000010011/1100000101001111011011001010000101/100101111100001111100101010101010/10011001011011110011010110101100/1010001111001101000000101001001/110001010010101010001111010011/10000100111111110110000100001/1100110001010110100101101010/101010011101100111110111111/10101110010010001011101101/1000101010100001111011010/100010001011100010100101/10010110100101000011111/1101100000101111111101/110100001110011011001/10000011100000101010/1111110101101101110/110001101101100110/10000000001011100/1011110101111010/101100001001001/10001001111100/1111011101000/111101011110/10100100101/1111110001/110110100/11001100/1000111/101111/11100/1010/110/11/1"
};
for (const [key, value] of Object.entries(masks)) {
  const n = Number(key), modulus = BigInt(n);
  const sign = value.split("/").map(s => [...s].map(x => x === "0" ? 1n : -1n));
  const assert = x => { if (!x) throw Error("invalid certificate"); };
  let row = [1n], coef = [1n];
  for (let j = sign.length - 1; j >= 0; j--) {
    let upper = [0n], cov = Array(row.length+1).fill(0n);
    assert(sign[j].length === row.length);
    for (let i = 0; i < row.length; i++) {
      upper.push(upper[i]+sign[j][i]*row[i]);
      cov[i] -= sign[j][i]*coef[i];
      cov[i+1] += sign[j][i]*coef[i];
    }
    let low = upper.reduce((a,b) => a < b ? a : b);
    row = upper.map(x => x + 1n - low); coef = cov;
  }
  assert(row.length === n && coef.every(x => (x-coef[0]) % modulus === 0n));
  assert(coef.reduce((a,b)=>a+b,0n)===0n);
  assert(coef.some(x => (x-coef[0])%(2n*modulus)!==0n));
  // Independent forward triangle check of realizability.
  for (const layer of sign) row = layer.map((s,i) => {
    const v = s*(row[i+1]-row[i]); assert(v>0n); return v;
  });
  assert(row.length === 1 && row[0] === 1n);
  console.log(n, "sharp");
}
```

The next test is whether the modular descent of coefficient vectors admits a uniform signed choice for all dyadic widths. The witnesses only establish the claim at the three named widths.