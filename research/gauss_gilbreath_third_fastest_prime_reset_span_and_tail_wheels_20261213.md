# The third admissible fastest reset span

Combine [Hardy's prefix valuations and first two spans](https://github.com/eliottcassidy2000/abstract-structures/commit/bd5f2e19c1fe8afc29eec9b541cd13fd8fedc4fd) with [the staircase's odd-prime append test](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452), as Ramanujan suggests. Here admissible means that the prime offsets do not fill all residue classes modulo any prime. It does not by itself assert that all listed offsets occur as consecutive primes.

**The third distinct admissible raw span of a fastest reset at cap Q=2^k is 2Q+14 for every k>=5. There are exactly two packets at that span:** retain the descending dyadic half-gap prefix and end it with (2,9) or (6,5), in place of (2,1). For k=3 and k=4 the third span is instead 2Q+10, uniquely attained by ending with (6,3).

## Fastest-time budget and two odd-prime vetoes

The command wall is uniquely the descending dyadic wall. Hardy's valuation condition forces every half-gap b at dyadic entry d to be d*(1+2c) with c a nonnegative integer. Number the raw spans as 2Q−2+4s, where s is the sum of c*d. For s=2 the only possible final two entries are (2,5) and (6,1). Subtract 2Q from all prime offsets. The unmodified prefix has residues given by negatives of consecutive powers of two; in either case it already contains both nonzero classes modulo 3 when k>=3. The final offset relative to 2Q is 6, a multiple of 3, so both are inadmissible.

At s=3 the only possible ends are (2,7) and (6,3). The relative last offset is 10, and the unchanged prefix covers the four nonzero classes modulo 5 for k>=5 (there are at least four consecutive powers even if the penultimate entry was changed). Both are therefore vetoed. When k=3 or 4, the end (6,3) does realize the command: appending 6 after the dyadic prefix produces the required 2, and the next append 3 sees centers 6,2,2,... and produces 1. Its last two relative offsets are 4,10. Only odd primes 3 or 5 could veto (the tuple has at most five points); modulo 3 it misses 0 and modulo 5 the k=3 prefix consists of -16,-8, and the k=4 prefix of -32,-16,-8. Adding 4 and 10 fills neither field. For k=3, (2,7) is not reachable, since two folds centered at 2 cannot send 7 to 1; for k=4 it is vetoed by 5 because the entire unmodified prefix has four powers.

At s=4 and k>=5 there are four candidates: (2,9), (6,5), (10,1), and (12,2,1) replacing the final two or three half-gaps. The last two are vetoed by 3 because they contain the relative offset 12 and the unchanged prefix already covers both nonzero classes. For (2,9), the successive fold centers for the final append are all 2; 9 goes to 7,5,3,1 at the first four folds, and remains at 1. For (6,5), the penultimate append gives 2 by repeated folds about 4, and the final append 5 goes directly to 1 at center 6 and remains 1 at subsequent centers 2. Their changed relative offsets are respectively {14} and {4,14}. Every odd prime except 7 misses 0. Modulo 7, 2 has order 3: the unchanged offsets occupy three classes and the last offsets add at most two, still not all seven. Thus both are admissible. The three smallest admissible Q=32 spans are 62,66,78.

## Exact wheel compiler for an arbitrary fixed suffix

Change only the last j half-gaps, keeping the prefix dyadic. After subtracting 2Q, the fixed prefix offsets are -2^a for consecutive a=j+1,...,k+1. Call the j remaining relative offsets T. At odd p the tuple is vetoed iff the complement of these powers is contained in T modulo p. In particular a prime with 2 of nonmaximal multiplicative order that can veto must have p<=2j−1: its order is at most (p−1)/2 and at most j omitted classes can be filled. A prime of maximal order must divide one of the offsets in T (to fill 0). Each modified relative offset is nonzero, since its 2-adic valuation equals that of the corresponding pure relative offset: all prior gap corrections are divisible by twice that power. Thus for a fixed suffix the candidate wheel is finite, with the prime divisors of the nonzero offsets supplying the only possible large primes. As k increases, the prefix grows to fill the same multiplicative subgroup in each of those finite tests, so admissibility eventually stabilizes. Separately, actual consecutive-prime realization can require a prime tuple argument and does not follow from this compiler.

## Exact consecutive-prime checks

At cap 8 the third-span packet begins 1523,1531,1543,1549; at cap 16 it begins 19777,19793,19801,19813,19819. Both third-span cap-32 types occur: (32,16,8,4,18) starts at 11,649,731, and (32,16,8,12,10) starts at 3,583,871. Trial-sieve through 12 million found no third-span packet for caps 64 through 512; this is only a finite cutoff.

```js
const N=12_000_000, isComposite=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!isComposite[p])
 for(let j=p*p;j<=N;j+=p)isComposite[j]=1;
const primes=[2];for(let i=3;i<=N;i+=2)if(!isComposite[i])primes.push(i);
for(let k=3;k<=9;k++){
 const base=Array.from({length:k},(_,i)=>2**(k-i));
 for(const tail of k<5?[[12,6]]:[[4,18],[12,10]]){
  const g=base.slice();g.splice(-2,2,...tail);
  const i=primes.findIndex((p,i)=>i+k<primes.length&&
    g.every((v,j)=>primes[i+j+1]-primes[i+j]===v));
  console.log(k,g,i<0?null:primes.slice(i,i+k+1));
 }
}
```
The reset occurs locally. Nothing here places it at the right depth to reach the fixed Gilbreath wall.
