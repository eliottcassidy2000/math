# Exact reserve ladder for the 25-site cap-83 core

The [collision-free 25-site projection](https://github.com/eliottcassidy2000/math/blob/748fe9629523c3d3c559f338a2bfdda86bea93ed/research/gilbreath-cap83-core-negative-association-and-exact-first-clearance.md) has an exact answer for *any* number e of missing secondary primes. Number the primes after 83 starting with 89 at position one.

- If the missing primes are announced before choosing the residue classes, the exact minimum cap is the **(25+e)-th** secondary prime.
- If all residue classes must be fixed in advance, the exact cap is the **25(e+1)-th** secondary prime.

| Missing primes e | 0 | 1 | 2 | 3 |
|--:|--:|--:|--:|--:|
| Classes chosen after loss | 223 | 227 | 229 | 233 |
| Classes fixed before loss | 223 | 367 | 521 | 677 |

The scope is this 25-site core only. Compare the full marked row's first reserve caps [223,229,239 with announced losses](https://github.com/eliottcassidy2000/math/blob/caf049637bceda8dd6e68a89c87968a99e813d8f/research/gilbreath-shift-thirty-cap83-lead-row-colored-pair-reserve.md) and [223,421,653 fixed](https://github.com/eliottcassidy2000/math/blob/11e451a3e434f0c2583d14e897a24822f6a8987b/research/fermat-gilbreath-cap83-frozen-multicover-all-loss-budgets.md).

## Why every batch of 25 works

Here is a general small-blocking lemma. Suppose m sites have distinct legal buckets at every prime, each prime blocks at most C sites, and each site is blocked by at most B primes in the entire bank. If B+C≤m, **any m distinct primes have a perfect site assignment**. For a subset of sites of size greater than C, every prime is adjacent to some site of the subset, so Hall holds. For a nonempty subset of size at most C, one chosen site alone has at least m−B≥C neighbors. This proves Hall for every subset, including arbitrary batches with early or late primes missing.

On this actual core, C=4 and B=5. Only primes at most 335 can be exceptional at all, so checking those proves both bounds for the infinite bank. For an informed choice, after e erasures at least 25 primes remain at the stated cap, and there is a matching. With a frozen choice, split the first 25(e+1) primes into e+1 disjoint batches of 25 and match each batch separately. Every site then has e+1 distinct certificates. These upper bounds are sharp because one prime can hit at most one core site. After e losses fewer than 25 remaining primes cannot cover it; a frozen assignment with fewer than e+1 hits at a site can lose all its hits.

```js
const A=[15,48,63,69,102,105,117,120,123,132,147,159,183,189,198,204,207,222,228,237,258,288,294,300,303], E=[0,30,62,99,137,167,215,245,275,305,335];
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
const P=Array.from({length:600},(_,i)=>84+i).filter(prime);
const H=p=>new Set(E.map(e=>e%p));
const absent=(x,p)=>H(p).has(x%p);
const C=Math.max(...P.map(p=>A.filter(x=>absent(x,p)).length));
const B=Math.max(...A.map(x=>P.filter(p=>absent(x,p)).length));
for(const p of P){
 const V=A.filter(x=>!absent(x,p)).map(x=>x%p);
 if(new Set(V).size!==V.length)throw Error("collision");
}
const informed=[0,1,2,3].map(e=>P[24+e]), frozen=[1,2,3,4].map(r=>P[25*r-1]);
if(B!==5||C!==4||informed.join()!=="223,227,229,233"||frozen.join()!=="223,367,521,677")
 throw Error("reserve");
console.log({B,C,informed,frozen});
```

This assigns compositeness certificates, not prime endpoints. The theorem assumes the original cap-83 prefix stays fixed.
