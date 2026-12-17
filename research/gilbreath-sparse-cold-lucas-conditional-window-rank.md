# The cold Lucas window is a triangular read, not a density assumption

The [sparse genuine-prime audit](gilbreath-actual-prime-sparse-lucas-audit-through-fifty-million.md) needs only enough cold ones to finish a reset test. Once hot heights have supplied a deficit B, the remaining query is the weight of a named cold Lucas window. Here is the exact conditional rank and a way to formulate the missing arithmetic estimate without supposing the individual cold bits are independent on primes.

Write g_h for the h-th most recent source half-gap bit, h=0,1,... . At right-edge address j the read is
    c_j = XOR over u subset j of g_u.
This follows from the audit's formula by using u=j−s, which bijects submasks of j with their complements within j. In particular c_j contains g_j once and no g_h with h>j. For any K,L≥0, pin all g_h with h<K. The map from the next L source bits to (c_K,...,c_(K+L−1)) is an affine bijection: the coefficient array is triangular with ones on the diagonal. The same holds if a fixed set of addresses is selected and all source bits off that set are pinned. This rank does not require a power-of-two length, complete dyadic blocks, or periodic input.

Consequences:
* The failure set "fewer than B ones in the next L cold reads" is an explicit union of exactly Σ_(b<B) binom(L,b) affine fibers in the space where the near tape is fixed. Every fiber fixes the named older source bits uniquely. No coefficient factor is paid per hot driver: they have already combined into one deficit B.
* If, in a probabilistic model, the next L source bits are uniform **conditional on the available near tape and the deficit**, the failure probability is exactly the binomial tail. More generally, if no source word has conditional mass bigger than 2^(−L+s), the failure probability is at most 2^s times that tail. This statement does not assume independence of the reported bits and does not infer the conditional hypothesis from one-bit balances.
* The first time the accumulated cold mass reaches B is preserved by this triangular address map. An endpoint total by itself does not give that first address. When a mask of selected cold addresses is imposed, reversing the source words provides a replay of the first-hit read rather than a Fourier average that forgets the addresses.

## Why a wheel alone cannot imply a cold density

Every binary half-gap word of any finite length occurs in a formally admissible odd-offset template. Choose P equal to the product of the odd primes up to the number of offset sites. Use half-gaps P for desired odd bits and 2P for desired even bits. All offsets are even and are multiples of each odd prime in the wheel; larger primes cannot be covered by so few sites. Thus even the all-zero word is admissible at every length. The construction claims neither consecutive prime realization nor that the geometric coldness hypotheses hold; it separates bare wheel admissibility from the conditional concentration estimate needed for the sparse certificate.

A useful next arithmetic target is a conditional counting bound for the small collection of fibers selected by the measured hot deficit, not equidistribution of all words or a global bound on the hot head. The exact sparse audit and this triangular reduction are compatible; neither proves that target.

## Small exact replay

With near source bits set to zero, reverse the raw input order before taking the depth-j apex, or use the direct triangular sum below. All K,L from 1 to 6 give the predicted binomial histogram.

```js
for(let K=1;K<=6;K++)for(let L=1;L<=6;L++){
 const hist=Array(L+1).fill(0);
 for(let m=0;m<1<<L;m++){
  let count=0;
  for(let j=K;j<K+L;j++){
   let x=0;for(let h=K;h<=j;h++)if((h&j)===h)x^=(m>>(h-K))&1;
   count+=x;
  }
  hist[count]++;
 }
 const expected=[1];for(let i=1;i<=L;i++)expected.push(expected.at(-1)*(L-i+1)/i);
 if(String(hist)!==String(expected))throw Error([K,L]);
}
```
