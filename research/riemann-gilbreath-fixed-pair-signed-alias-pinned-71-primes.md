# A fixed signed alias after 71 genuine initial primes

The [22-prime fixed pair](https://github.com/eliottcassidy2000/math/blob/87c9f1c2d33193e3fea7ad912eb00328ea1965fc/research/gilbreath-signed-linear-height-collar-pinned-22-primes.md) extends to a common genuine prefix of 71 primes, ending at 353. Continue the two rows by constant gaps 208 and 210. Their entire parity and comparison arrays agree, including ties, for all widths. Their apices are respectively 1 and 3 on every width 258+128k, k≥0. These are two fixed synthetic rows of linear height, not width-by-width choices and not consecutive-prime tails.

## Certificates

The first difference rows share their initial actual gaps, then have the two distinct constant even tails. Both transition signs are positive. The second difference rows are supported within the first n−1 sites for a prefix of n primes, and differ only in the last entry: 204 and 206 in the main example. Use zero padding on the right; support cannot expand. Advance the two words together until the first repeat of the pair, verifying each comparison sign before taking absolute values. Every later comparison is therefore covered by the finite replay. The top parity sequences agree, so all later parities agree by XOR. At pair-state index t the first entry is the apex for width t+3.

| Initial primes | Last prime | Constant gaps | Preperiod, period | Recurrent widths in one cycle |
|---:|---:|:---|:---|:---|
| 22 | 79 | 48, 50 | 13, 32 | 33, 34 |
| 34 | 139 | 160, 162 | 94, 64 | 129, 130 |
| 35 | 149 | 152, 154 | 222, 64 | 258 |
| 36 | 151 | 96, 98 | 94, 64 | 129, 130 |
| 38 | 163 | 80, 82 | 28, 64 | 65, 66 |
| 46 | 199 | 116, 118 | 92, 64 | 129, 130 |
| 48 | 223 | 148, 150 | 170, 64 | 193, 194 |
| 66 | 317 | 214, 216 | 191, 128 | 258 |
| 68 | 337 | 192, 194 | 190, 128 | 258 |
| 70 | 349 | 226, 228 | 191, 128 | 258 |
| 71 | 353 | 208, 210 | 194, 128 | 258 |

In particular the period-128 pair at n=71 first repeats at state 322, from state 194, and there is only one 1-versus-3 width in that cycle. The table gives independent verified examples, not an exclusion of other gaps or widths.

```js
const verify = (n,g)=>{
const p=[]; for(let x=2;p.length<n;x++){let ok=true;for(let d=2;d*d<=x;d++)if(x%d===0){ok=false;break;}if(ok)p.push(x);}
const step=(row,pad=false)=>row.slice(0,pad?row.length:row.length-1).map((x,i)=>(row[i+1]??0)-x);
const a=h=>step(step([...p,p.at(-1)+h]).map(Math.abs)).map(Math.abs);
let l=a(g),r=a(g+2);const seen=new Map(),hits=[];
for(let t=0;;t++){
const key=JSON.stringify([l,r]);
if(seen.has(key))return {p:p.at(-1),g,l0:a(g).at(-1),r0:a(g+2).at(-1),first:seen.get(key),next:t,hits:hits.filter(h=>h[0]>=seen.get(key)+3)};
seen.set(key,t);
if((l[0]===1&&r[0]===3)||(l[0]===3&&r[0]===1))hits.push([t+3,l[0],r[0]]);
const u=step(l,true),v=step(r,true);
if(u.some((x,i)=>Math.sign(x)!==Math.sign(v[i])))throw Error("mismatch at "+t);
l=u.map(Math.abs);r=v.map(Math.abs);
}
};
const w=verify(71,208);
if (w.p!==353 || w.l0!==204 || w.r0!==206 ||
    w.first!==194 || w.next!==322 || JSON.stringify(w.hits)!=="[[258,1,3]]") throw Error(JSON.stringify(w));
```

Three distinct checks motivated the replay: [Ferrers address survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates sites from times; [two-end binomial certificates](https://github.com/eliottcassidy2000/math/blob/ac7a0c0bef37e41807a2a2c2fcac924114532902/research/gilbreath-positive-collar-pinned-terminal-semigroup.md) explain why one cannot swap in a shared terminal value without a separate check; and [the periodic prime-tail wheel](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md) explains why the low-height synthetic rays aren't a candidate for an infinite prime tail. The result rules out identification by signed parity plus a longer pinned initial segment and a polynomial height ceiling alone. It does not resolve whether such fixed pairs exist after arbitrarily long prefixes.
