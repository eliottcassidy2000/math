# An all-prime-admissible trigram alias for the local Gilbreath order test

The [actual bigram witnesses](https://github.com/eliottcassidy2000/math/blob/784fa6c29e3ab39a2ebb25b0e1e55d4dcde76a92/research/gilbreath-consecutive-prime-directed-bigram-order-alias.md) and the [synthetic k-gram pulse](https://github.com/eliottcassidy2000/math/blob/07751e81d5f1768fc900ab22d63df4e72b8d505d/research/gilbreath-directed-k-gram-sharp-synthetic-blind-width.md) leave a distinction: the width-eight synthetic trigram pulse cannot pass mod 3. Here is a width-eleven alias that passes **every** prime wheel, even when both windows must use the same marked wheel start. It gives actual consecutive-prime windows only **conditional on Dickson's prime-tuples conjecture**, not an unconditional prime witness.

The two half-gap words are
```
[1,2,4,6,5,4,6,8,4,6,2]
[1,2,4,6,8,4,6,5,4,6,2].
```
In the directed trigram graph, whose vertices are two-letter words, the walks exchange two loops based at (4,6): append (5,4,6) or (8,4,6). Thus the inventories agree; the first and last three letters are (1,2,4) and (4,6,2). Their total physical span is 96. The exact first non-one in their local leading difference traces occurs at depths 4 and 7.

## Common wheel and consecutiveness

The two offset sets are respectively
```
0 2 6 14 26 36 44 56 72 80 92 96
0 2 6 14 26 42 50 62 72 80 92 96.
```
Their union has 15 sites. A simultaneously safe starting residue at primes 2,3,5,7,11,13 is, respectively, 1,2,2,3,1,1. No prime ≥17 can be filled by a set of 15 sites. Thus simultaneous wheel admissibility is unconditional.

For the conditional step, separate the two windows by a fixed H>96 divisible by the primes through 23, for example 223092870. The combined two-window prescription has 24 positions. At primes ≤23 it reduces to the common admissible union just checked; no prime ≥29 can have all classes filled. Force each unwanted intermediate odd site in either window to be composite by choosing a different prime larger than H+96 for that site and assigning its own starting residue. No desired position is thereby made composite at any of those selected primes, since all pairwise differences are less than the guards. CRT produces one starting progression. On that progression the 24 affine prime forms are admissible at the guard primes by construction and elsewhere by the preceding wheel check. Dickson gives infinitely many actual pairs there, with their stated fixed separation. For large starts the guarded intermediates are larger than their guards, and the even intermediates are already composite. The two windows are therefore consecutive under the conjecture.

## Exact replay of the unconditional part

```js
const A=[1,2,4,6,5,4,6,8,4,6,2],B=[1,2,4,6,8,4,6,5,4,6,2];
function off(v){const w=[0];for(const s of v)w.push(w.at(-1)+2*s);return w;}
function dep(v){v=v.slice();let d=0;for(let n=v.length;n;n--,d++){
 if(v[0]!==1)return d;for(let j=0;j+1<n;j++)v[j]=Math.abs(v[j]-v[j+1]);
}return d;}
const hist=w=>w.slice(2).map((_,i)=>w.slice(i,i+3).join(":")).sort().join();
if(hist(A)!==hist(B)||dep(A)!==4||dep(B)!==7)throw Error("alias");
for(const [p,a] of [[2,1],[3,2],[5,2],[7,3],[11,1],[13,1]])
 if([...off(A),...off(B)].some(x=>(x+a)%p===0))throw Error("common wheel");
if(new Set([...off(A),...off(B)]).size!==15||off(A).at(-1)!==96||off(B).at(-1)!==96)throw Error("offsets");
```
