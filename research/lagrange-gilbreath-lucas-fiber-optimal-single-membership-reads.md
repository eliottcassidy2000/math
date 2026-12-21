# One Lucas column question per bit: optimal adaptive readout of the charge-table fiber

The [exact fiber classification](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) recovers a low address from the *existence* of a pair of ones at each dyadic separation across all charge-one syndromes. Here a literal query is more restrictive: choose one particular nonzero syndrome of width s, and ask whether its minimum charge is one. This single-pattern model has the information-theoretic best adaptive depth for every s≥2.

Let P=2^m be the least power of two at least s. At s=P/2+1, m queries suffice and are necessary. At all other s in that scale, m+1 are the exact worst-case budget. In particular the 121 tables at width 64 are distinguishable in seven such membership queries. A branch with an invisible high bit uses only six.

## A specified syndrome tests each low bit

The support of Pascal row j mod 2 is S_j={x:x bitwise-subset j}. Charge one means being a nonzero width-s window of its zero-padded support, up to reversal. Reversal does not change the pattern set, because reflection x↦j−x preserves S_j.

Suppose the lower bits already read give l=j mod D, where D=2^i<P. Ask about the one pattern with support
```
{0} ∪ { D−l+u : u∈S_l }.
```
Its span is exactly D<s. If bit i is absent, S_j has no two points separated by D: its residues lie in the lower half mod 2D. Hence the answer is no.

If bit i is present, fix all higher one bits to one, the largest upper address. The final upper-address block consists of S_l followed at distance D by its copy. Start the window at the final point l of the first copy (plus the upper-address offset): it includes the specified second copy, and all positions beyond its endpoint are zero because this is the last upper-address block. The answer is yes, regardless of unknown higher bits. Starting at D=1 and proceeding in increasing order therefore costs exactly one literal membership query per low bit.

Let a be the resulting low address. If the fiber classification says the high bit is visible (a<P−1, highest zero H, t=a mod H and s≥P−t+1), ask about the pattern obtained from S_(a+P) in the window starting at t. Its marked points t and P are both present whereas their separation P−t exceeds the entire span a of S_a. This single query decides the high bit. Invisible branches need no last query.

## Optimality

The existing fiber count N(s) is exactly P at s=P/2+1 and strictly between P and 2P otherwise. Binary transcript counting gives the matching lower bounds m and m+1. This proves optimal *worst-case* depth, not that every individual branch needs m queries, nor that a fixed nonadaptive bank has the same cost.

This is a local lookup result for the universal charge cosets. It does not observe a prime half-gap, change the cap of a real-prime ledger, or certify a new row of the infinite Gilbreath array. Compared with Zeckendorf's guarded digit, the point is stronger than just omitting a hidden bit: each test is implementable by one specific visible pattern from the already decoded address.

## Finite replay

```js
const p2=s=>1<<Math.ceil(Math.log2(s));
function raw(s,j){let L=new Set;for(let k=0;k<j+s;k++){let w=0n;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===(k-i))w|=1n<<BigInt(i);if(w)L.add(w);}return L;}
function decode(s,j) {
 let a=0,Q=0,S=raw(s,j),P=p2(s);
 for(let D=1;D<P;D*=2){
  let w=1n;for(let u=0;u<=a;u++)if((u&a)===u)w|=1n<<BigInt(D-a+u);
  if(S.has(w))a+=D;Q++;
 }
 if(a<P-1){let H=1<<Math.floor(Math.log2((P-1)^a)),t=a%H;
  if(s>=P-t+1){let w=0n;for(let i=0;i<s;i++)if(((i+t)&(P+a))===i+t)w|=1n<<BigInt(i);if(S.has(w))a+=P;Q++;}
 }
 return [a,Q];
}
let checked=0;
for(let s=2;s<=100;s++){let P=p2(s);for(let j=0;j<2*P;j++){let [a,Q]=decode(s,j);if(a!==j&&a!==j-P)throw Error([s,j,a]);if(a!==j){let x=[...raw(s,j)].sort().join(),y=[...raw(s,a)].sort().join();if(x!==y)throw Error([s,j,a]);}checked++;}}
if(checked!==14676)throw Error('census');
console.log({checked});
```
