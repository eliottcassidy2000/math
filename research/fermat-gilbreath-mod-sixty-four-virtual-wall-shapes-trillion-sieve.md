# The sharp full-mod-64 shapes: actual-prime obstruction through one trillion

In the [pinned equal-span virtual-1 model](https://github.com/eliottcassidy2000/abstract-structures/blob/dff1056db08649d6902c693d22423b9e51ba1d6f/research/gilbreath-virtual-wall-full-residue-alias-sharp-depth-eight.md), there is just one depth-eight shape pair at full modulus 64. The two exact marks are:
```text
0 2 6 12 14 26 60 126 246
0 2 6 12 14 26 60  62 246
```
Both templates are admissible even in union. Nonetheless neither template occurs as nine consecutive odd primes at starts ≤10^12. Among starts above 257 there are 266 and 201 marked all-prime tuples respectively. Every one contains at least one *additional* prime at a skipped even offset. For starts through 257, direct checking finds no complete consecutive window for either shape. This is an exact upper height for **the search**, not a general exclusion of either shape. No Gilbreath wall claim follows.

Replay the [exact existing sieve](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md) up to `let T=[]`, then:
```js
const L=[[0,2,6,12,14,26,60,126,246],[0,2,6,12,14,26,60,62,246]];
for(let i=0;i<2;i++){
 for(let n=3;n<=257;n+=2){
   const q=Array.from({length:247},(_,j)=>j).filter(j=>prime(n+j));
   if(String(q)===String(L[i]))throw Error("small witness");
 }
 const h=search(L[i],258,1000000000000);
 if(h.length!==[266,201][i] || h.some(x=>!x[1].length))throw Error("census");
}
```
