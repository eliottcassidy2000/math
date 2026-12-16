# Inverting an equal-mean clean prime pair by divisors

The [clean-pair census through 2011](https://github.com/eliottcassidy2000/math/blob/d0ba8bbfaa136595c2ebe9ed95031e926d3ca127/research/gilbreath-clean-tail-equal-mean-convex-order.md) finds a particularly good swap at survival 3445/3456. Fix that exact mean instead of fixing the prime cutoff. **There are exactly four collision-free prime pairs with this mean on the leading 39-site row, at any prime size.** The global worst pair includes 2027, just beyond the old ceiling. The best pair clears two live sites 217/115 times as often as the worst.

## Finite inversion with no prime cutoff

For allowed-class counts a,b the one-site survival is (1−1/a)(1−1/b). If it equals 1−u/v in lowest terms, rearrangement gives the exact identity
```
(ua−v)(ub−v) = v(v−u).
```
Both factors are positive because u/v=1/a+1/b−1/(ab)>1/a and likewise for b. Conversely each positive divisor pair of v(v−u) whose two factors are −v mod u recovers exactly one pair a,b. On a literal E-mark wheel the prime realizing a must lie in [a+1,a+|E|], so this decides all literal candidates without a search cutoff. The collision-free test still uses the actual set of sites; it is not assumed from the mean.

For u/v=11/3456, the product to factor is 11,905,920. There are 13 allowed-class pairs before imposing primality and clean residues. The four physical pairs are:

| primes | allowed counts | two-site clearance |
|:--|:--|:--|
| 383, 2027 | 372, 2016 | 2/(372·2016) |
| 389, 1867 | 378, 1856 | 2/(378·1856) |
| 467, 1019 | 456, 1008 | 2/(456·1008) |
| 587, 701 | 576, 690 | 2/(576·690) |

The best-versus-worst ratio is 217/115 (about 88.7% higher); limiting the search to 2011 instead gives 203/115 (about 76.5%). This is a global extremum at **one pinned mean**, not an optimization over all possible means. Given a prefix, the change in overall clearance is still gated by its chance of leaving exactly two sites.

```js
const S=69797929287393764063439298823113n,E=[0,30,62,99,137,167,215,245,275,305,335];
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
const R=Array.from({length:334},(_,i)=>i+1).filter(r=>!E.includes(r)&&
 Array.from({length:82},(_,i)=>i+2).filter(prime).every(p=>(S+BigInt(2*r))%BigInt(p)!==0n));
function bank(a){
 let out=[];
 for(let p=a+1;p<=a+E.length;p++)if(prime(p)){
  const V=new Set(E.map(e=>e%p)),W=R.map(r=>r%p);
  if(p-V.size===a&&new Set(W).size===R.length&&W.every(x=>!V.has(x)))out.push(p);
 }
 return out;
}
const u=11,v=3456,Z=v*(v-u),out=[];let integerRows=0;
for(let d=1;d*d<=Z;d++)if(Z%d===0){
 const e=Z/d;if((d+v)%u||(e+v)%u)continue;
 integerRows++;const a=(d+v)/u,b=(e+v)/u;
 for(const p of bank(a))for(const q of bank(b))if(p!==q)out.push([p,q,a,b]);
}
if(integerRows!==13||out.map(row=>row.slice(0,2).join(",")).join(";")!==
 "383,2027;389,1867;467,1019;587,701")throw Error("census");
if(115*out[0][2]*out[0][3]!==217*out[3][2]*out[3][3])throw Error("ratio");
console.log(out);
```


## The later 29/5 comparison also exhausts its mean

For the [through-10,000 best swap](https://github.com/eliottcassidy2000/math/blob/fa0af6598fe5e1c001ce958cbfb416d84e5af019/research/gilbreath-clean-tail-equal-mean-prime-pairs-through-ten-thousand.md), substitute u=25, v=9072 in the exact procedure above. There are five allowed-count divisor pairs. Only (378,9048) and (546,1080) give clean prime pairs on this row: (389,9059) and (557,1091). Consequently 29/5 is also global at **that** survival, 9047/9072, with no cutoff in the prime sizes. This makes no assertion about how large the ratio can get at a different mean.
