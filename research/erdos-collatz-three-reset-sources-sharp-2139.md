# The third named reset gives a sharp Collatz square-mark price of 2139/4

The [price-1603/3 test](https://github.com/eliottcassidy2000/math/blob/43f4c2c70c3e4225049710849df82ca200bda5b4/research/erdos-collatz-source-885-sharp-1603.md) found a new cheap failed reset at base state 1741 (leading exponent 4, residue 476 mod 1265). Name every reset word below price 885 at that third source as well; the first two stay at 885 and 820. Then

    100k + 152h >= 2139m,

where k counts odd steps, h counts halvings, and m counts square-sum marks in a hypothetical positive cycle. The inequality is sharp in this graph relaxation only.

The limiting path moves to a fourth reset source:

    71029 11042 10098 13244 17402 3773 8610 15484 15939 71029.

It spends 38 original slack for eight marks. The generic reset now wants lift 15939→11042, or 1012→312 mod 1265 and 0→3 mod 7. No eligible word below price 885 supplies that landing: precisely three words match modulo 1265, at prices 833, 871 and 884, and none has the correct mod-7 transport. The new witness does not traverse the deferred-pair auxiliary. This supports [Parmenides's active-constraint diagnosis](https://github.com/eliottcassidy2000/abstract-structures/blob/496ee4750cf4afaffece9a4b02b50b7cd995b1c4/abstract-concepts/collatz-deferred-square-pair-not-on-the-534-face.md): a heavier deferred-pair charge alone does not address the cheap generic reset.

## Exact replay

Use the [price-534 replay](https://github.com/eliottcassidy2000/math/blob/d50f14177a6aba3d5944af757a01c95ff6e0bbf4/research/erdos-collatz-four-exact-transports-sharp-534.md) through its build and test definitions; change the following two expressions inside build:

- In the normal reset entry, replace the threshold adjustment with `(i===src?threshold-782:i===2486?other-782:i===1741?885-782:0)`.
- Add `[1741,476,885]` to the array of named sources.

Then execute:

```js
const Z=build(885,160,820), N=71031, map=new Map();
for(const [u,v,m,s] of Z.E){
 const k=3*(N*u+v)+m;
 if(!map.has(k)||s<map.get(k))map.set(k,s);
}
const E=Array.from(map,([k,s])=>[Math.floor(Math.floor(k/3)/N),Math.floor(k/3)%N,k%3,s]);
const T=test(E,4,19);
if(Z.E.length!==700962||E.length!==610294||T.passes!==18||T.max!==361)
 throw Error(JSON.stringify(T));
const W=[71029,11042,10098,13244,17402,3773,8610,15484,15939,71029];
let s=0,m=0;
for(let i=1;i<W.length;i++){
 const e=E.filter(e=>e[0]===W[i-1]&&e[1]===W[i]).sort((a,b)=>a[3]-b[3])[0];
 if(!e)throw Error("missing witness");
 m+=e[2];s+=e[3];
}
if(s!==38||m!==8)throw Error([s,m]);

let prices=[],wrong=0;
for(let n=24;n<=27;n++)for(let g=4;g<=(n-3)/2;g++){
 const price=25*g+38*(n-g);
 if(price>=885)continue;
 for(const w of comp(n-g-4,g-1))if(w.at(-1)&1){
  const word=[4,...w];
  if(image(1012,word,1265)!==312)continue;
  prices.push(price);
  if(image(0,word,7)===3)wrong++;
 }
}
if(prices.sort((a,b)=>a-b).join()!=='833,871,884'||wrong)throw Error([prices,wrong]);
```

The minimum-slack compression preserves every rank inequality, since a larger slack at equal endpoints and mark count is weaker. The new rank certifies R(v)−R(u)≥19m_e−4s_e. Omitted edges have slack at least 161 and 4·161>361+38. Closed paths telescope back to the stated coefficient. As in the previous reset test, a leading exponent of 4 forces h≥g+3 and no word with n≥28 can cost below 885.
