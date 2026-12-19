# A fixed signed Gilbreath alias after 130 genuine initial primes

Extend the [71-prime certificate](https://github.com/eliottcassidy2000/math/blob/bec6e33d1d8ef9ab99638664b83f23b259a91331/research/riemann-gilbreath-fixed-pair-signed-alias-pinned-71-primes.md). Pin the first 130 primes, through 733, and continue by constant gaps 268 and 270. The two resulting infinite rows agree on all comparison signs, including ties, and all parities. Their apices are respectively 1 and 3 at each width **514+256k**, k≥0. The tails are intentionally synthetic, not consecutive-prime sequences. The height grows linearly and the parity/sign ambiguity persists for a single fixed pair, not a different pair at each width.

The last genuine gap is 6, so the second-difference words coincide except at their last site, with entries 262 and 264. The top rows have the same parity coordinatewise, and their first two layers of comparison signs agree: both gaps are even, exceed 6, and are followed by exactly constant gaps. From the second-difference row onward all sites beyond the finite word are zero. Evolve the two finite words by the absolute difference with right padding, checking each sign before taking the absolute value. The first pair-state repeat is from index 383 to 639, giving period 256. The state at index t gives the apex at width t+3; the single recurrent residue with unordered readings {1,3} is width 514 modulo 256. Thus 639 finite steps certify the infinite comparison statement.

The recurrent occurrence at 514 is 2 beyond 512, just as the earlier certificate at 258 is 2 beyond 256. These are observed marked widths in two verified cycles; this does not assert a rule for arbitrary pinned prefixes or a theorem about the first failure on actual prime input. The [prime-template wheel constraint](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md) still precludes taking a fixed arithmetic-progression tail as an infinite run of primes.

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

const out=verify(130,268);
if (out.p!==733 || out.l0!==262 || out.r0!==264 ||
    out.first!==383 || out.next!==639 || JSON.stringify(out.hits)!=="[[514,1,3]]")
  throw Error(JSON.stringify(out));
```
