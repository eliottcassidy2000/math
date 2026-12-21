# Four quadratic graphs for a four-site failure

A pure four-omission failure has integer multilinear degree at least two by the [deletion-cube lower bound](./hardy-gilbreath-three-omissions-delayed-and-zero-cubic.md). Classify abstract equality cases: h is an integer table on four Boolean sites, h is 0 or 1 off 1111, and h(1111)≥2. Up to relabelling sites the four quadratic tables are:

```
h                                      quadratic support      full height   labelled count
x2*x3+x1*x4                             matching               2              3
1-x3-x4+x2*x3+x1*x4+x3*x4               path P4                2             12
1-x1-x3-x4+x1*x2+x1*x3+x1*x4+x3*x4      triangle + pendant    2             12
1-sum(xi)+sum_{i<j}(xi*xj)              tetrahedral K4         3              1
```

These are literal coefficient support graphs, not an assertion of prime realizability. The tetrahedral table takes heights 1,0,0,1,3 by mask size. All four tables have overflow indicator exactly the degree-four AND.

The integer Möbius transform of each of the 2^15 proper-point assignments, extended temporarily by value zero at the full point, determines whether a quadratic completion exists. All cubic coefficients must vanish, and the single quartic coefficient fixes the last value uniquely. The replay counts all 28 candidate tables. Direct substitution checks the representatives; their orbit sizes 3,12,12,1 already exhaust the candidate counts in the four disjoint signatures.
```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const count={};
for(let w=0;w<1<<15;w++){
 const a=Array.from({length:16},(_,x)=>x===15?0:w>>x&1);
 for(let j=0;j<4;j++)for(let x=0;x<16;x++)if(x>>j&1)a[x]-=a[x^(1<<j)];
 if(a.some((v,x)=>pc(x)===3&&v!==0)||a[15]>-2)continue;
 const key=[-a[15],a.filter((v,x)=>pc(x)===2&&v!==0).length].join(",");
 count[key]=(count[key]??0)+1;
}
console.log(count); // { "2,4":12, "3,6":1, "2,2":3, "2,3":12 }
```

## Finite prime comparison

On the first 256 actual prefixes from 3, omit the next prime and choose three more omission ranks among 2..23, then continue through rank 24. Of 394,240 masks, 7,686 fail; in 157 every proper subset remains binary through rank 24. At the first failing endpoint, 154 of those height tables have degree four and three have degree three. None is quadratic. The three cubic examples omit (13,19,31,37), (29,41,53,59), and (61,113,127,131) from prefixes ending at 11,23,59 and first fail at 41,61,137 respectively. This is a finite nonappearance, not a general impossibility.
