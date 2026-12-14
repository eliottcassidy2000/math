# A unit-gap programmable parity rail: ternary obstruction and sharp fixed codebook repair

Start from [Euclid's half-lattice write](https://github.com/eliottcassidy2000/abstract-structures/commit/cb7d6a1e4b73db036923cfc3d5a936e79e538fa7). The original gaps below are positive **half-gaps**, so the source label changes by twice the stated gap. Put the marked rail at alternate heights 1 and 1+B, beginning with 1, with B an even positive integer. On the other rail use midpoint m=1+B/2 to write zero, or m+kB with a positive integer k to write one. The sequence is between successive marked sites, so every word of n written bits uses n+1 marked sites.

Take an odd squarefree wheel modulus Q>=3. Call a fixed B,k codebook universal for Q if every finite bit word has a starting source residue for which all source labels are units mod Q. Then

    universal for Q  iff  B = -2 mod Q and k = 0 mod Q.

In particular the smallest possible B and k are 2Q-2 and Q. This is a fixed-codebook optimum, not an optimum over all dynamically chosen alternate heights.

## Why the cheap first codebook fails already at three

For the original k=1 (the high interleaved site 1+3B/2), with at least two programmed positions, a tape can avoid multiples of 3 only when B=1 mod 3 and **every bit is zero**. Conversely that all-zero tape works in that residue case. To see it, for half-gap residues mod 3, delete the zeros. The remaining residues must alternate 1,2, since the permitted prime labels have only two phases and each nonzero half-gap toggles their phase with fixed orientation. Conversely any such alternating list has a suitable start.

If B=0 mod 3 every gap reads 1. If B=1 mod 3 the marked gap residues alternate 1,2, the zero-write gap reads 0, and any one-write gap reads 1, adjoining a marked 1. If B=2 mod 3, the first three marked residues are 1,0,1 and the two interleaved residues are nonzero; no four-term alternating nonzero list can start and end at the same value. The exception of a source label actually equal to 3 is deliberately outside the unit-wheel model.

## Sharp universal repair

For necessity, it is enough to test the homogeneous all-zero and all-one infinite runs via their finite prefixes. On the all-zero run, a four-half-gap block advances the source label by 4(B+2). If this is nonzero mod a prime p|Q, p block-start labels hit every residue for any starting phase. Thus B=-2 mod p. The all-one run adds another 4kB to the block advance, forcing k=0 mod p because B is now a unit at p. This argument even permits separate starting residues for the two runs.

Conversely, under these two congruences both interleaved heights read 0 mod Q. The marked heights read 1,-1 in alternation. Start at -1 mod Q (and odd); the labels consequently stay at ±1 mod Q for any bit sequence. For the minimum pair B=2Q-2,k=Q the interleaved heights are Q and Q(2Q-1), with the first half-gap still 1. For Q=3 the cheap pair 3,7 must be replaced by 3,15. The label construction works for every word at once with the same phase.

## The Rule 90 quotient and its arithmetic scope

Between different marked heights the two-tick absolute difference is zero precisely at their midpoint among these two symbols; the higher symbol lies outside and gives B. Both original residue classes differ by B/2 mod B. One tick puts every neighboring difference in B/2+B Z; the next puts both rails in B Z. With a binary marked rail 0,B and opposite inputs on the B lattice, the next two-tick transition is adjacent XOR (the one strictly intermediate real height, B/2, is no longer allowed). Thus arbitrary words survive the wheel repair as exact seeds, and thereafter the compressed one-sided Rule 90 rule is unchanged. This is not Rule 30.

For any fixed finite word, include every odd prime up to the number of source labels in Q. The resulting finite offset set is admissible at every prime: the extra primes have more residues than labels, and the doubled gaps give one parity class. This does not yield consecutive-prime occurrences or actual prime tuples at scale one. The [cubic wheel with fixed initial half-gap](https://github.com/eliottcassidy2000/abstract-structures/commit/c900c59111914c157ffc4ce2efdb0906f0f8854a) uses a different carrier but shares the separation of a fixed local gap from the wheel's other degrees of freedom.

## Exact replay

Tests all 6,096 cheap-codebook cases for the specified sizes and 6,132 repaired words on the listed wheels:
```js
function mod(x,q){return ((x%q)+q)%q}
function gcd(x,y){return y?gcd(y,x%y):Math.abs(x)}
function tape(B,k,n,bits){
 let g=[1];for(let j=0;j<n;j++)g.push(1+B/2+(((bits>>j)&1)?k*B:0),1+B*((j+1)&1));return g;
}
const levels=g=>g.slice(1).map((x,i)=>Math.abs(x-g[i]));
function good(g,Q,t){
 if(gcd(t,Q)!==1)return false;
 for(let x of g){t=mod(t+2*x,Q);if(gcd(t,Q)!==1)return false}
 return true;
}
let local=0, repaired=0;
for(let B=2;B<=24;B+=2)for(let n=2;n<=8;n++)for(let bits=0;bits<2**n;bits++){
 let ok=[1,2].some(t=>good(tape(B,1,n,bits),3,t));
 if(ok!==(B%3===1&&bits===0))throw Error('obstruction');
 local++;
}
for(let Q of [3,5,15,21,105,1155]){
 let B=2*Q-2;
 for(let n=1;n<=9;n++)for(let bits=0;bits<2**n;bits++){
  let g=tape(B,Q,n,bits);
  if(!good(g,Q,Q-1))throw Error('repair');
  for(let [d,H] of [[2,levels(levels(g))]])for(let j=0;j<n;j++)
   if(H[2*j]!==B*((bits>>j)&1))throw Error('write');
  repaired++;
 }
}
console.log({local,repaired});
```
