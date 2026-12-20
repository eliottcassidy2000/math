# Fixed Paley torus reads at all exact and bounded corruption radii

Extend [Gauss's radius-four/five calculation](./gauss-paley7-radius-four-five-adaptive-versus-fixed.md) for the 240 labelled Paley(7) torus words. A read gives one original arc direction.

**Exact radius:** for every r=3,...,18 the entire feasible family of fixed banks is unchanged. All even pair distances are 6,10,12,14; every even support larger than six contains a six-support. Sizes through 2r are the eligible differences when r≤10; for r>10 complement the supplied word, mapping radius r to 21−r. Thus the known 9/10/14 optimum counts for clean/one-erasure/one-lie reads and 945/42/105 optimal banks apply throughout.

**At-most radius:** every difference of size at most 2r matters, including odd sizes. Across the entire orbit the inclusion-minimal supports have size 6, 7, or 9. There are 490, 210, and 105 of these respectively, so this model stabilizes for every r≥5, at every required hit multiplicity. The clean and noisy minima are:

| Radius at most | Clean | One announced erasure | One silent lie |
|---|---:|---:|---:|
| 3 | 9 (945) | 10 (42) | 14 (105) |
| 4 | 10 (525) | 12 (105) | 15 (217) |
| 5+ | 10 (210) | 14 (10,605) | 15 (217) |

Parentheses count every optimal bank. Each row is counted by checking whether every eligible difference support is hit at least 1, 2 or 3 times. In the at-most model necessity follows by splitting the changed positions between the errors; sufficiency is the usual distinction of the original words on the trusted readout.

## Replay
Run the linked Gauss code through the definitions of `boards` and `fixed`, stopping before `const A=[adaptive`. Append:
```js
const D=new Map(),pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
for(let i=0;i<boards.words.length;i++)for(let j=0;j<i;j++){
 let x=boards.words[i]^boards.words[j],d=pc(x);if(!D.has(d))D.set(d,new Set);D.get(d).add(x);
}
const H={};for(const [d,S] of D){let h={};for(let v of S){let n=[...D.get(6)].filter(l=>(l&v)===l).length;h[n]=(h[n]??0)+1;}H[d]=h;}
const wanted={6:{1:490},7:{0:210},9:{0:105,1:1260},10:{2:1260},
 11:{2:1260},12:{10:1260,20:105},14:{14:210},15:{42:70,52:420},21:{490:1}};
if(JSON.stringify(H)!==JSON.stringify(wanted))throw Error("containment");
const atMost=eval("("+fixed.toString().replace("&&pc[d]%2===0","")+")");
const out=[3,4,5].flatMap(r=>[1,2,3].map(k=>{let z=atMost(boards,r,k);return [z.min,z.num];}));
if(out.join()!=="9,945,10,42,14,105,10,525,12,105,15,217,10,210,14,10605,15,217")
 throw Error("optima");
```

This concerns universal fixed banks on the labelled orbit, not every tournament or adaptive reading.
