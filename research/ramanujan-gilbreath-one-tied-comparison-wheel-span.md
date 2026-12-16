# Width eight: the sharp span with exactly one tied comparison

The [real consecutive-prime witness](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) has one tie **among the three minority sites**, but there are thirteen ties in all. Those two meanings of “one tie” have different answers. All coordinates below use increasing-gap orientation and zero-based columns; height one compares source gaps.

| Requirement | Minimum endpoint-admissible span | Tied site | Minimizing gaps |
|---|---:|---|---|
| Exactly one of the 28 comparisons tied; either label | **446** | (2,0), majority | (8,10,12,18,30,56,112,200) |
| Exactly one of the 28 comparisons tied; minority | **462** | (4,0), minority | (2,4,8,16,30,56,120,226) |
| Sole tie required at a sixth-row minority site | **612** | (6,0), minority | (6,8,12,24,46,86,160,270) |

All displayed optima are unique up to reversal. The first still has three genuine minority reversals; the other two have two. The [known consecutive weak window](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) of span **96** is already optimal if only one *minority label* must tie and all majority ties remain permitted. Its increasing orientation is (2,4,6,8,10,12,20,34), with twelve extra ties. The finite certificate for that last minimum uses the same enumeration below while allowing majority zeros (the half-span bound is then 48). The [span-220 one-reversal tape](https://github.com/eliottcassidy2000/math/blob/5debe1e6fa443c60de5ff1afe401f941fe3f7da2/research/gilbreath-weak-cubic-exactly-one-reversal-wheel.md) answers a different predicate: it ties two minority labels.

## Exact exhaustive bound

Let u0,...,u4 be the nonnegative entries of the third forward row in half-gap units. The first three comparison rows in the orientation used are nonnegative, so taking successive prefix sums with first entries e,d,g reconstructs the lower rows bijectively. Here g≥1 and d,e≥0, and the half-span is
```
8g+28d+56e+35u0+20u1+10u2+4u3+u4.
```
The only possible fourth-row orientation assignments are (+,−,−,+) and (−,+,+,−); the fifth and seventh rows are positive assignments, and the sixth is (+,−) or (−,+). Test actual comparisons against these assignments, allowing zero at exactly one site for the three tabulated exceptions. Each integer parameter has an explicit cap from its positive coefficient, and a half-span cap of 306 includes feasible representatives for all claimed minima. No larger candidate can improve any minimum.

When the only tied comparison is a fourth-row minority one, its index must be 0 in this orientation: all other fifth-row comparisons are strictly positive, so the fourth-row magnitudes strictly increase and only the first can vanish. If the sole tie is instead at the sixth row, the same argument at the seventh row forces column 0. These are the only possible single minority ties, so the two minority rows in the table cover all possibilities. For the permissive minimum, the replay drops the exactly-one-total constraint but keeps exactly two genuine minority reversals.

Offsets of a viable tape must omit a residue modulo each of 3,5,7 (evenness handles 2 and nine points cannot cover a larger prime). This test requires all large endpoints to be prime; it does not test whether the unmarked interior positions are composite. The two shortest literal templates are not claimed to be realized on consecutive primes. [An independent 462-template sieve](https://github.com/eliottcassidy2000/math/blob/3e36b4c8272a1e2e97eef86e54ba1a04010835d3/research/fermat-gilbreath-one-minority-tie-sharp-span-96-versus-462.md) found no consecutive occurrence through 10^8. The sixth-row template already has prime endpoints at start 1277, but it contains extra primes, including 1279.

```js
function census(cap){
const W=[35,20,10,4,1],u=Array(5).fill(0),res={};
const accept=[[1,-1,-1,1],[-1,1,1,-1]];
function visit(S){
 const R=[u.slice()];let rr=u.slice(), signs=[];
 while(rr.length>1){const d=rr.slice(1).map((z,k)=>z-rr[k]); signs.push(d.map(Math.sign));rr=d.map(Math.abs);R.push(rr)}
 const mask=[];
 for(const a of accept)for(const b of [[-1,1],[1,-1]]){
  const s=[a,[1,1,1],b,[1]];
  if(s.some((a,h)=>a.some((z,j)=>z*signs[h][j]<0)))continue;
  const mn=s.flatMap((a,i)=>a.flatMap((k,j)=>k===-1?[[i,j,signs[i][j]]]:[]));
  const live=mn.filter(x=>x[2]===-1).length;if(live===0)continue;
  const tie=signs.flatMap((v,h)=>v.flatMap((x,j)=>x===0?[[h+4,j]]:[])); const z=tie.length; if(z>1)continue;
  mask.push({label:z?tie[0].join(':'):null,upperZeros:z,live});
 }
 if(!mask.length)return;
 for(let g=1;8*g+S<=cap;g++)for(let d=0;8*g+28*d+S<=cap;d++)for(let e=0;8*g+28*d+56*e+S<=cap;e++){
  const span=8*g+28*d+56*e+S;let a=u.slice(),lowerZero=[];let h=3;for(const x of [e,d,g]){a.forEach((z,j)=>{if(z===0)lowerZero.push(h+':'+j)});h--;const b=[x];for(const x of a)b.push(b.at(-1)+x);a=b}
  const o=[0];for(const v of a)o.push(o.at(-1)+2*v);if(o.at(-1)!==2*span)throw Error("span");
  const admissible=[3,5,7].every(p=>new Set(o.map(x=>x%p)).size<p);
  const cat=new Set(mask.flatMap(x=>lowerZero.length+x.upperZeros===1?["live"+x.live+":"+(x.label??lowerZero[0])]:[]));
  for(const key of cat){const z=res[key]??={raw:null,wheel:null,rawTapes:[],tapes:[],seen:0,passed:0};z.seen++;if(z.raw===null||span<=z.raw){if(span!==z.raw)z.rawTapes=[];z.raw=span;z.rawTapes.push(a.map(x=>2*x));}
   if(admissible){z.passed++;if(z.wheel===null||span<=z.wheel){if(span!==z.wheel)z.tapes=[];z.wheel=span;z.tapes.push(a.map(x=>2*x));}}}
 }
}
function rc(i,S){if(i===5){visit(S);return}for(let x=0;8+S+W[i]*x<=cap;x++){u[i]=x;rc(i+1,S+W[i]*x)}}
rc(0,0);return res}

const x=census(306), want={"live3:2:0":[199,223],"live2:4:0":[211,231],"live2:6:0":[237,306]};
for(const [k,v] of Object.entries(want))
 if(!x[k]||[x[k].raw,x[k].wheel].join()!==v.join()||x[k].tapes.length!==1)throw k;
if(Math.min(...Object.values(x).map(v=>v.wheel??Infinity))!==223)throw Error("global minimum");

```

To replay the permissive minimum, change the test `if(z>1)continue;` to no rejection, replace the category expression by `mask.filter(x=>x.live===2).map(()=> "permissive")`, and use half-span cap 48. It returns one minimizing increasing tape at half-span 48. The real-prime proof of its reflection is already in the cited consecutive-prime ledger.

The [sharp longest-gap versus span card](https://github.com/eliottcassidy2000/abstract-structures/blob/7b10220803200c1e77b9ad072604c84605502dfe/abstract-concepts/minimum-sign-gaps-span-versus-largest-gap.md) separates two size objectives. Here a different separation is decisive: a tied minority label changes the count of genuine reversals, while a tied majority label need not. This is a named-site test, not a proof about Gilbreath's leading wall.
