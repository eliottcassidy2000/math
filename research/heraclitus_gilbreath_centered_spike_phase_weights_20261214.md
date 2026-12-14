# A centered spike can pass the prime wheel with the fewest possible phases

**PROVED, local wheel only.** Builds on [Ramanujan's exact amplitude-support calculation](https://github.com/eliottcassidy2000/math/blob/32d6ff1ba239d8ba44c17b252686ee8c46eca2b6/research/ramanujan_gilbreath_centered_spike_exact_prime_wheel_density.md) ([Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797265271746709)). The new observable counts *starting residues*, not just which amplitudes have at least one. Compare the older [root ownership versus scalar return example](https://github.com/eliottcassidy2000/math/blob/2b5a849199f69e08b0706c37da5b46819f8e86b3/05-knowledge/results/prime_terminal_20261113_1610/repairs/README.md): it motivates retaining a marked lift count, not a mathematical dependency.

Let the normalized prime offsets be [0,k−1] and [k+c,2k+c−1], for k≥2 and c≥1, scaled by 2m with every odd prime ≤k dividing m and no prime in (k,2k] dividing m. Set W=prod_(k<p≤2k) p. Let A(c) count starting residues modulo W for which no listed position vanishes modulo any prime dividing W. At a prime p in the wheel let h=p−k and s=(k+c) mod p, 0≤s<p. The number of starts is
```
A_p(c) = max(0,h−s) + max(0,h−(p−s)).
```
Indeed the forbidden starts are the two opposite offset arcs (a common invertible normalization has no effect on cardinality). Their complementary arcs both have h positions, and their intersection has the two displayed, disjoint linear overlap pieces. This formula works also at any p>2k not dividing 2m, though those primes are not in W.

On the wheel, h<p/2. The complete histogram of A_p as c varies modulo p is:
- zero occurs p−2h+1 times;
- each value 1,…,h−1 occurs twice;
- h occurs once (coincident arcs, s=0).
In particular sum_c A_p(c)=h², also clear by counting ordered pairs of positions in the complementary arc. CRT makes A(c)=prod A_p(c) and makes all the component weights independent under uniform amplitudes. The uniform *admissible* amplitude has mean weight prod h²/(2h−1). If instead drawing uniformly from surviving (amplitude, start) pairs, the weight at a prime is size-biased: each intermediate value j has probability 2j/h², and h has probability 1/h. These laws only use residues, not a prime model. Total surviving pairs modulo W number prod h² exactly.

**A sharp hostile case.** At c=1, s≡1−h mod p; for h=1 the arcs coincide with just one point in their complement, and for h>1 their complements intersect in just one point. Thus **c=1 leaves exactly one starting residue modulo W**, attaining the smallest positive weight, while c≡−k mod W attains the largest weight prod(p−k). In fact the unique start for c=1, in normalized coordinates modulo each p, is −k: the union of the two offset arcs is every residue except k. On drawing uniformly among admissible amplitudes, the probability of the class c≡1 is 1/prod(2h−1); on drawing a surviving pair, it is 1/prod h². The ratio of the latter to the former has logarithm −(1+o(1))k. To see this, log((2h−1)/h²)=−log h+O(1). PNT gives pi(2k)−pi(k)~k/log k and, for fixed 0<δ<1, about (1−δ)k/log k primes above (1+δ)k, where log h=log k+O_δ(1). Bound the whole sum from above by (pi(2k)−pi(k)) log k and then send δ down to zero.

At k=4, among locally admissible amplitude classes mod 35, one has start weight 3, two have weight 2 and two (including 1) have weight 1. So uniform admissible amplitudes give the class 1 probability 1/5, while drawing a surviving amplitude–start pair gives it 1/9. All amplitudes still have the same binary Pascal *support* for their positive-depth edge tolls. This is another instance of the marked four-vertex XOR lesson in the [proof thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797200239324729): the parity projection retains support or cancellation but does not retain multiplicity; here the required sidecar is the missing start set at each prime. Nothing here lifts a wheel residue to an actual consecutive-prime packet or bounds the anchored prime-3 wall.

## Replay

Paste into a JS runtime. Exhausts every shift in the declared wheel range.
```js
let checked=0;
for(let k=2;k<=90;k++) for(let p=k+1;p<=2*k;p++){
  let prime=true;
  for(let d=2;d*d<=p;d++) if(p%d===0) prime=false;
  if(!prime) continue;
  const h=p-k, hist=Array(h+1).fill(0);
  for(let c=0;c<p;c++){
    const seen=new Set();
    for(let i=0;i<k;i++){seen.add(i);seen.add((k+c+i)%p);}
    const a=p-seen.size, s=(k+c)%p;
    if(a!==Math.max(0,h-s)+Math.max(0,h-(p-s))) throw Error('overlap');
    if(c===1 && (a!==1||seen.has(k))) throw Error('unit spike');
    hist[a]++; checked++;
  }
  if(hist[0]!==p-2*h+1||hist[h]!==1||hist.slice(1,h).some(x=>x!==2))
    throw Error('histogram');
}
if(checked!==74244) throw Error('census');
```
