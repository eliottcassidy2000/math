# Startup span wheels from 19 through 24 appends

Extending [Gauss's exact startup census through 18](https://github.com/eliottcassidy2000/math/blob/6ba66e8d569d2eccf4df92563e9949a1eb6e33b6/research/gauss-gilbreath-startup-span-wheel-frontier-through-18.md) on the same 45 old prefixes (primes 3 through 199), the minimum is still four divisibility guards at every horizon 19 through 24. All minima, for each horizon, are:
 
| Appends | All minimum wheels |
|---|---|
| 19–22 | {3,5,7,11} and {3,5,7,13} |
| 23–24 | {3,5,7,11} only |

The answer is identical whether the last endpoint is pinned to the actual future prime, or the total span is merely bounded by it. These are finite startup results, not a full million-prefix claim for horizons above ten.

The shrinkage is explained by a pair of literal pinned witnesses. At horizon 19 after prime 53 take the endpoints
```
61 71 73 79 83 89 97 101 103 107 109 113 121 127 131 137 139 143 149
```
The only composites are 121 and 143, so once {3,5,7} is kept the fourth guard must be 11 or 13. At horizon 23 after prime 19 take
```
29 31 37 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107 109 113 121 127
```
The only composite is 121=11², so *every* successful wheel there must contain 11, even wheels larger than the minimum. The extra positions let a single square retain the obstruction that earlier needed two composites.

## Exact reproduction

Use the linked Gauss replay up to, but not including, its `const results=[];` line. Its witness-directed branching applies here unchanged. The bound 400 on the prime list still suffices because no site in this panel reaches 400. Append:
```js
for(let k=19;k<=24;k++)for(const pin of [false,true]){
 const a=sweep(k,pin), key=a.wins.map(w=>w.join(",")).sort().join(";");
 const want=k<=22?"3,5,7,11;3,5,7,13":"3,5,7,11";
 if(a.cap!==4||key!==want)throw Error("frontier "+k+" "+pin);
}
for(const [p,v,q] of [
 [53,[61,71,73,79,83,89,97,101,103,107,109,113,121,127,131,137,139,143,149],"121,143"],
 [19,[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,121,127],"121"]
]){
 const n=P.indexOf(p);let d=prev[n],t=p,bad=false;
 for(let z of v){d=fold(d,(z-t)/2);t=z;bad||=d.at(-1)>1;}
 if(!bad||t!==P[n+v.length]||v.filter(z=>!P.includes(z)).join()!==q)
   throw Error("witness");
}
```
