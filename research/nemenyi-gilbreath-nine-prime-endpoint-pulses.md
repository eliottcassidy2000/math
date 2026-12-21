# Both missing nine-prime endpoint pulses occur

The [billion-range census](https://github.com/eliottcassidy2000/math/blob/2a638ff34cec6a078f8ec33bbc4c266a1fc83bc4/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md) realized six of the eight unit-scale one-hole outputs at nine sites. Here are the two remaining outputs. Both have half-gap drift 6 and total span 94.

| Third row | First prime | Offsets of the nine consecutive primes |
|---|---:|---|
| 100000 | 2271010117 | 0,12,22,36,46,60,70,84,94 |
| 000001 | 1653126499 | 0,10,24,34,48,58,72,82,94 |

The offset lists are reflections of each other. For the first, the half-gaps are (6,5,7,5,7,5,7,5); for the second they occur in reverse order. The corresponding seam bonds are 0 and 7. Thus **all eight literal third rows are realized by actual consecutive primes at width nine**. This does not claim these are the earliest witnesses.

For endpoint pulses among windows above 7, drift 6 is the smallest possible. Both reflections impose the same drift test. Test the odd-prime wheel {3,5,7} for M=2,…,6 and either sign of the deviation at the first non-seam bond: every choice below 6 fails, and only deviation −1 survives at drift 6. At that drift, the permitted starting residues mod 210 are {127,187} for the left pulse and {139,199} for the right. The two witnesses meet those tests. The wheel was used to find candidates; exact trial division certifies primality and adjacency.

```js
const L=[0,12,22,36,46,60,70,84,94],R=L.map(x=>94-x).reverse();
const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
function prime(n){if(n<2)return false; for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [root,offs,want] of [[2271010117,L,"100000"],[1653126499,R,"000001"]]){
  const found=Array.from({length:95},(_,i)=>i).filter(i=>prime(root+i));
  if(!equal(found,offs)) throw Error("adjacency");
  let a=found.map(x=>x/2);
  for(let i=0;i<3;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
  if(a.join("")!==want)throw Error("row");
}
const phases=offs=>Array.from({length:210},(_,i)=>i)
  .filter(r=>offs.every(v=>[2,3,5,7].every(p=>(r+v)%p!==0)));
for(let m=2;m<=6;m++)for(const s of [-1,1]){
  const o=[0];for(let j=0;j<8;j++)o.push(o[j]+2*(m+(j===0?0:s*(-1)**(j-1))));
  if(!equal(phases(o),m===6&&s===-1?[127,187]:[]))throw Error("wheel");
}
if(!equal(phases(R),[139,199]))throw Error("reflection");
```

This closes a finite carrier-realization question, not the Gilbreath leading-wall conjecture.
