# Shallow caps four and five: the wheel bounds are already final

[Neményi's through-13 computation](https://github.com/eliottcassidy2000/math/blob/78e2f756bb3a18a8befd2b1062e0cbcf3b4ca508/research/nemenyi-gilbreath-capped-shallow-entry-prime-wheel-gates.md) bounds cap-four and cap-five binary-entry words by 22 and 31 gaps. Both bounds are attained by **globally admissible** patterns, so increasing the wheel alone cannot improve either bound. The following words have adjacent half-gap differences at most one:
```
B=4: 1 2 1 2 3 4 3 2 3 4 3 3 3 2 3 4 3 2 3 4 3 2
B=5: 1 2 3 4 3 3 2 3 4 5 4 5 4 3 2 3 4 3 2 3 3 3 4 3 2 1 2 3 4 3 3
```
Their spans in ordinary prime coordinates are 120 and 188. To form the offset sets, take 0 and all twice-cumulative half-gap sums. The following table gives one missing offset residue for each relevant prime.

| cap | 2 | 3 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 4 | 3 | 5 | 9 | 3 | 3 | 7 | automatic | automatic |
| 5 | 1 | 1 | 4 | 3 | 7 | 4 | 4 | 8 | 16 | 18 | 4 |

Primes larger than the number of sites cannot be covered by the offset residues. Negating the listed missing residues chooses an allowed phase, and CRT combines the choices for each fixed wheel. For cap five, 17 has exactly one missing residue (4) and so forces a starting phase of 13 mod 17. At the cap-four endpoint, 17 still allows two starting phases. This is a phase constraint on the marks, not information about interlopers.

## Upper bound and conditional sharpness on consecutive primes

For Q=15015, the state records last residue r and last gap g. An arc appends h with |g-h|<=1 and gcd(r+2h,Q)=1. Memoized exact longest path gives 22 and 31 from 7,425 and 9,405 possible first oriented edges, counting the first gap. The code below independently replays the finite upper bounds and the witnesses.

Assume the prime-tuples conjecture for finite admissible systems of linear forms with common positive leading coefficient. Then each displayed pattern occurs infinitely often as *consecutive* primes. For every unmarked integer offset y in the span, choose a distinct prime q_y exceeding the span. Impose x=-y modulo q_y. These CRT conditions make every interloper composite for large x and leave every marked offset nonzero modulo each q_y. On the resulting progression the marked forms are still admissible: at the new primes they are fixed nonzero; everywhere else the progression is invertible modulo the prime and the original pattern was admissible. Under the conjecture all the marked forms are simultaneously prime infinitely often. Combined with the wheel upper bound, this makes 22 and 31 conditionally sharp for sufficiently large starting primes, not unconditionally attained. No implication for moving deeper binary entry or the wall rooted at 2 is asserted.

## Replay
```js
const words=[
 [1,2,1,2,3,4,3,2,3,4,3,3,3,2,3,4,3,2,3,4,3,2],
 [1,2,3,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,3,4,3,2,1,2,3,4,3,3]];
const gcd=(a,b)=>b?gcd(b,a%b):a,Q=15015;
for(let B=4;B<=5;B++){
 const D=new Int16Array(Q*(B+1)).fill(-1),w=words[B-4],s=[0];
 for(let i=0;i<w.length;i++){
   if(w[i]>B||i&&Math.abs(w[i]-w[i-1])>1)throw Error("word");
   s.push(s.at(-1)+2*w[i]);
 }
 for(const p of [2,3,5,7,11,13,17,19,23,29,31])
   if(new Set(s.map(x=>x%p)).size===p)throw Error("not admissible");
 function grow(r,g){
   let i=r*(B+1)+g;
   if(D[i]===-2)throw Error("cycle");if(D[i]>=0)return D[i];
   D[i]=-2;let z=0;
   for(let h=Math.max(1,g-1);h<=Math.min(B,g+1);h++){
     let t=(r+2*h)%Q;if(gcd(t,Q)===1)z=Math.max(z,1+grow(t,h));
   }
   return D[i]=z;
 }
 let top=0,count=0;
 for(let r=0;r<Q;r++)if(gcd(r,Q)===1)for(let g=1;g<=B;g++){
   let t=(r+2*g)%Q;if(gcd(t,Q)===1){count++;top=Math.max(top,1+grow(t,g));}
 }
 if(top!==w.length||count!==[7425,9405][B-4])throw Error("upper bound");
}
```
