# The 885 reset test gives a sharp Collatz square-mark price of 1603/3

In the [price-534 graph](https://github.com/eliottcassidy2000/math/blob/d50f14177a6aba3d5944af757a01c95ff6e0bbf4/research/erdos-collatz-four-exact-transports-sharp-534.md), name every eligible reset word of price below 885 at source 2247, not just the ones that could land at the previous witness. Leave source 2486 at threshold 820 and retain the same four selectively transported transitions. The result is

    75k + 114h >= 1603m.

Here a mark is an odd Collatz step for which the two labels sum to a square. The inequality is necessary for any hypothetical positive cycle, and sharp only for the relaxation. Charging the separately studied deferred two-mark transitions cannot by itself break this particular witness, which uses twelve one-mark edges and a generic reset.

The sharp twelve-mark walk is:

    71029 10654 14329 10934 12439 3465 8533
    6580 1694 1449 4809 34629 12187 71029

It spends 51 old slack at the generic reset from lift 12187 (base 1741, exponent 4, residue 476 mod 1265), and one slack at 6580→1694. The reset lands at lift 10654 (base residue 257 mod 1265). This is a new seam, not a rescaling of the thirteen-mark witness.

I checked the next landing immediately. Among all eligible words with price below 885, precisely one, 411417, supplies both required residue transfers (476→257 mod 1265 and 0→0 mod 7). It passes the mod-81 square test but already fails mod 16. Thus this limiting relaxed walk again has no matching cheap marked step. This is another instance of why the archived 144/1440 comparison depends on which intermediate mark is checked. It is not a cycle exclusion.

## Replay

Use the verified [price-534 replay](https://github.com/eliottcassidy2000/math/blob/d50f14177a6aba3d5944af757a01c95ff6e0bbf4/research/erdos-collatz-four-exact-transports-sharp-534.md) through its build and test function definitions. Replace its calls and assertions with:

```js
const Z=build(885,130,820), T=test(Z.E,3,13);
if(Z.E.length!==534839||T.passes!==17||T.max!==237)
 throw Error(JSON.stringify(T));
const cycle=[71029,10654,14329,10934,12439,3465,8533,6580,
             1694,1449,4809,34629,12187,71029];
let s=0,m=0;
for(let j=1;j<cycle.length;j++){
 const u=cycle[j-1],v=cycle[j];
 const e=Z.E.filter(e=>e[0]===u&&e[1]===v).sort((a,b)=>a[3]-b[3])[0];
 if(!e)throw Error('witness');
 s+=e[3];m+=e[2];
}
if(s!==52||m!==12)throw Error([s,m]);
let candidates=[];
for(let n=24;n<=27;n++)for(let g=4;g<=(n-3)/2;g++){
 if(25*g+38*(n-g)>=885)continue;
 for(const w of comp(n-g-4,g-1))if(w.at(-1)&1){
   const W=[4,...w];
   if(image(476,W,1265)!==257||image(0,W,7)!==0)continue;
   candidates.push([W.join(''),local(4,w,4,81,3),local(4,w,4,16,2)]);
 }
}
if(JSON.stringify(candidates)!=='[["411417",true,false]]')
 throw Error(JSON.stringify(candidates));
```

The integer inequality on the retained edges is R(v)−R(u)≥13m_e−3s_e; the maximum rank is 237 and 3·131>237+26 covers every omitted edge. As always the original graph slack telescopes to 25k+38h−530m. No reset with n≥28 can cost below 885, because the leading exponent 4 implies h≥g+3.
