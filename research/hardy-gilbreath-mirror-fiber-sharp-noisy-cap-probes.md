# Sharp noisy cap probes for the Gilbreath mirror fiber

The [six-gap mirror decoder](https://github.com/eliottcassidy2000/math/blob/22f43f11548e99265de1deaed773cfe398a453be/research/gilbreath-full-skyline-hidden-height-mirror-decoder.md) uses one appended maximum and the known parity to recover a hidden height when the reflecting sum is odd. Here we allow any hypothetical append and read only the new maximum, never its address. All probes start from the same incoming edge, not from one another's outputs.

For old edge `(4,1,x,S,1,14)`, with `S≥23` and `1≤x≤S`, the sharp budgets are:

| Prior knowledge | Exact cap reports | One arbitrarily wrong cap report, fixed distinct appends |
|---|---:|---:|
| Parity unknown | 2 | 4 |
| S even, parity known | 2 | 4 |
| S odd, parity known | 1 | 3 |

The two clean appends are 5 and 6. The four noisy appends are 5,6,7,8. On the odd known-parity branch, appends 4,5,6 already suffice for one error. More generally, in either hard branch, if `S≥4t+12`, then `2t+2` fixed distinct caps are necessary and sufficient for `t` arbitrary bad reports.

## Exact law and lower bounds

For append `g≥0`, put `c=||g−4|−1|` and `B=max(g,|g−4|,c)`. When `g≤S`, the cap is
```
C_g(x) = max(B, y, S−y),   y=|x−c|.
```
Indeed `y≤S`, followed by `w=S−y`, then `|w−1|`, then `||w−1|−14|`. For positive w the last can only compete when it is `15−w≤S−w=y); when w=0 the last is 13. For `g>S` the cap is just g, since each old entry is at most S and absolute subtraction never increases the running maximum.

With no parity mark, the folded part has at most `floor(S/2)+1 < S` values, and truncating from below at B cannot create more. If S is even with incoming parity known, the folded part stays in just one parity class and has at most `floor(S/4)+1 < S/2` values, still too few. Thus *every* single physical append is noninjective in either hard branch, not only the actual append 5. Correction of t arbitrary report errors requires Hamming distance at least `2t+1`. With only `2t+1` probes this would demand that each individual report be injective. This proves the fixed-bank lower bound `2t+2` in the hard branches.

## Why shifted centers repair the loss

With `g=5+c` and `0≤c≤2t+1`, the assumed bound on S makes `B≤S/2` and `c<S/2`; the truncation is inactive. For `x<z`, equal caps at c mean either equal distances to c, or the two distances sum to S. The former gives `2c=x+z`. For the latter, a center between x and z cannot work because `z−x<S`; a center to the right cannot work because `2c<S); and a center to the left gives `2c=x+z−S`. The two candidate centers differ by S/2, so at most one lies in this bank. Thus the `2t+2` caps have distance at least `2t+1`. With t=0 or t=1 the specified banks also work directly at all S≥23.

If S is odd and parity known, the mirror candidates for centers 0 and 1 have opposite parity; in the latter case `x−1` is nonnegative and injective. Appends 4,5,6 give centers 1,0,1, all with inactive truncation, so each individual report identifies x on the given parity class. In this branch the three reports correct one arbitrary error by majority of decoded heights.

The only actual common prime append used in the [source example](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md) is 5 at S=23. All other probes are conditional queries to the finite difference map, not selectable prime gaps. A supplied string of actual gaps can instead [synchronize different incoming states](https://github.com/eliottcassidy2000/math/blob/6122a6410e9be6044752aaaab741512ac00faac5/research/weil-gilbreath-first-touching-join-twenty-append-synchronization.md); that observation model is different.


## Feedback and the finite supply of individually injective probes

In both hard branches the lower bound also applies with **adaptive** choices. Whatever the first probe, pick two distinct heights giving the same first answer. Over the next at most `2t` probes, whenever their true answers differ, report one of the two alternatingly. Each hidden height has at most t lies along this shared transcript, even though later probes depend on previous reports. Thus no adaptive method with `2t+1` probes can distinguish them. The fixed bank already attains `2t+2`.

For odd S and known incoming parity, the complete list of individually injective append sizes is:

- Odd hidden heights: `2,3,4,5,6`.
- Even hidden heights: `1,2,3,4,5,6,7`.

For odd heights only centers 0 and 1 survive, and for even heights center 2 also survives: then `|x−c|=x−c` on the whole allowed class and the two reflected values would have opposite parity. At every remaining center, two same-parity values are symmetrically placed about c inside the allowed interval, so they give the same cap. Appends above S are constant. These checks also explain why distinctness matters; with rereads one can repeat a single injective probe indefinitely.

Consequently, for *fixed distinct* probes and `S≥4t+12`, the odd-S optimum is `2t+1` for `t≤2` on odd heights, and for `t≤3` on even heights. Beyond those thresholds it is `2t+2` in either class: a bank of size `2t+1` can correct t errors only if each constituent probe is injective, and the shifted-center bank gives the matching upper bound. For example, three arbitrary bad reports cost eight probes for odd heights but seven for even heights. These claims do not assert the odd-S feedback optimum beyond the thresholds.

## Integer replay

```js
function cap(S,x,g){let v=g,r=g;for(const a of [4,1,x,S,1,14]){v=Math.abs(v-a);r=Math.max(r,v);}return r;}
function check(S){
  const xs=Array.from({length:S},(_,i)=>i+1);
  const banks=[[5,6],[5,6,7,8],[4,5,6]];
  for(let i=0;i<S;i++)for(let j=i+1;j<S;j++){
    const [x,y]=[xs[i],xs[j]];
    const dist=g=>g.filter(k=>cap(S,x,k)!==cap(S,y,k)).length;
    if(dist(banks[0])<1||dist(banks[1])<3)throw Error([S,x,y]);
    if(S%2&&(x-y)%2===0&&dist(banks[2])!==3)throw Error([S,x,y,"odd"]);
  }
  for(let g=0;g<=S+1;g++){
    const c=Math.abs(Math.abs(g-4)-1), B=Math.max(g,Math.abs(g-4),c);
    const rows=xs.map(x=>cap(S,x,g));
    if(new Set(rows).size===S)throw Error([S,g,"unmarked"]);
    if(!(S%2))for(const bit of [0,1])if(new Set(rows.filter((_,i)=>(i+1)%2===bit)).size===S/2)throw Error([S,g,bit]);
    for(const x of xs){const y=Math.abs(x-c);const want=g>S?g:Math.max(B,y,S-y);
      if(rows[x-1]!==want)throw Error([S,g,x,want,rows[x-1]]);
    }
  }
}
for(let S=23;S<=180;S++)check(S);

for(let S=23;S<=181;S+=2)for(const b of [0,1]){
 const xs=Array.from({length:S},(_,i)=>i+1).filter(x=>x%2===b);
 const g=Array.from({length:S+2},(_,i)=>i).filter(i=>new Set(xs.map(x=>cap(S,x,i))).size===xs.length);
 const w=b?[2,3,4,5,6]:[1,2,3,4,5,6,7];
 if(g.join()!=w.join())throw Error([S,b,g]);
}

```
