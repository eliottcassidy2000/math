# One wrong read: eight universal adaptive reads, three local

[Weil's consecutive-prime example](https://github.com/eliottcassidy2000/math/blob/15b02aded0d040724bee393c13c69dcac3206245/research/weil-gilbreath-shared-face-deadline-optimal-linear-read.md) has one exceptional five-bit compressed coefficient word: 7 is the only word that can miss the fourth hit by prefix length 29; the actual word is 2. Allow at most one erroneous reply, arbitrary linear bits, and no querying the identical linear form twice on a path. The exact universal budgets there are **eight adaptive**, **nine fixed**. The actual word has a certificate using just **three** chosen reads. This is a reading theorem conditional on that known plateau, not a prime-renewal statement.

## General adaptive theorem for a singleton

For m≥3, deciding whether an unknown binary m-vector equals a prescribed word costs exactly m+3 adaptive reads in the worst case. Subtract the prescribed word from the responses, so the bad word is zero.

Upper bound: read the m coordinate bits, getting syndrome s. At Hamming weight at least two, reject zero. If s=e_i, zero could have spent its lie to make that 1. Query i+j and i+k with j,k distinct and different from i. The sole nonzero consistent word with a lie unspent is e_i, which has to answer 1 twice in the absence of a lie. Every other nonzero consistent word e_i+e_l already spent its lie and gives at least one 1. Therefore both answers are zero only for the zero hypothesis. If s=0, read the sum of all coordinates. A 0 rules out all e_i, which already spent their lie. A 1 leaves only zero and e_i with lies spent in every viable case. Two distinct non-coordinate masks, each different from the all-ones mask, whose union covers every position, now distinguish them. For example use complements of two different singletons.

Lower bound: follow the truthful all-zero transcript, of length L. Every nonzero vector must produce at least two 1s along that bank or it could imitate the transcript with one lie. Thus L≥m+1. Suppose the total budget were m+2.
- If L=m+1, the image code must be the even-weight hyperplane: its one parity check has every coefficient nonzero, or a unit vector would occur. On the branch with only the last answer 1, zero is feasible with its lie spent, and so are the m vectors whose codewords are the last unit plus one other unit. These are a basis of the even-weight hyperplane. The only form that distinguishes all of them from zero is the last form already queried, so the one remaining distinct query cannot suffice.
- If L=m+2, no weight-two codeword can use the last coordinate of the transcript, or it would imitate zero's last-response lie. The first m forms must therefore be independent: a nonzero vector in their kernel would have to give 1 in both last positions. In the coordinate system of those first m forms, the penultimate form must be all ones; otherwise some e_i yields either a forbidden weight-one codeword or a weight-two codeword using the last slot. On the branch with first m answers zero and the penultimate answer 1, all e_i and zero have spent their lie. The only final form that distinguishes them is the already queried all-ones form. This is again impossible.

## Fixed bank and selected certificate at the prime window

A fixed bank must separate zero from every nonzero word by distance at least three even though only one distinguished word matters. Its linear image therefore has minimum distance three. In dimension five the disjoint radius-one balls require 2^5(L+1)≤2^L, excluding L≤8. Length nine is attained by five coordinate reads plus four checks with 4-bit systematic syndrome columns (3,5,9,6,10); the other four columns are the distinct unit vectors. No two read forms repeat.

For Weil's actual word 2 and its only bad alternative 7, the three masks 1,4,3 all distinguish them. One flipped read cannot change the majority relative to word 7. Two reads never certify reliably against a single lie: one can match the first answer to one hypothesis and the second to the other. This places the finite example at (3 selected, 8 adaptive universal, 9 fixed universal), compared with the noiseless one-versus-five result.

## Replay

12,248 input/lie histories across dimensions three to nine, the 31 nonzero fixed-bank differences at dimension five, and the three masks on the named word.

```js
console.log((()=>{function parity(n){let p=0;while(n){p^=1;n&=n-1}return p}
function run(x,m,lie){let T=[],F=(1<<m)-1;function query(a){if(T.includes(a))throw Error('repeat');T.push(a);return parity(x&a)^(T.length===lie);}
let s=0;for(let i=0;i<m;i++)s|=query(1<<i)<<i;let good;if(s&(s-1))good=true;else if(s){const [a,b]=Array.from({length:m},(_,i)=>1<<i).filter(x=>x!==s);const x=query(s|a),y=query(s|b);good=!!(x|y);}else if(!query(F))good=false;else{const x=query(F^1),y=query(F^(1<<(m-1)));good=!!(x|y);}return{good,depth:T.length};}
let total=0;for(let m=3;m<=9;m++){let d=0;for(let x=0;x<1<<m;x++)for(let j=0;j<=m+3;j++){const R=run(x,m,j);if(R.good!==!!x)throw Error([x,m,j]);d=Math.max(d,R.depth);total++;}if(d!==m+3)throw Error(d);}
const columns=[3,5,9,6,10],mask=columns.reduce((s,_,k)=>s|(1<<k),0);
for(let a=1;a<=mask;a++){let y=0,w=0;for(let i=0;i<5;i++)if(a>>i&1){y^=columns[i];w++;}for(let j=0;j<4;j++)w+=y>>j&1;if(w<3)throw Error('distance');}
if([1,4,3].some(x=>parity(x&7)===parity(x&2)))throw Error('anchor');
return total;})());
```
