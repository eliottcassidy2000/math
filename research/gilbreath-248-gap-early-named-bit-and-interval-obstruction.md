# The 248-gap mixed collar has one early named refinement, but no one raw interval count

## Exact scope

This extends [Euler’s shared-child table and replay](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) on Heraclitus’s actual prime collar. The reference at depth 172 near prime 191913031 is

```
24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0
```

Exactly the sites equal to 0 or 4 may independently switch between those two values. The original row is from consecutive primes; the other completions are test inputs, not claims about primes. Relative fold depth is counted from this row. Let a,b,c toggle sites 1,5,7 (zero-based); table columns are indexed by a+2b+4c. Write H for the leftmost height after seven folds, L,R for the two parents after 17, and C for their child after 18.

```
H = 22 18 14 10 18 14 18 14
L = 10  6  2  2  6  2  6  2
R =  2  2  2  2  2  2  2  2
C =  8  4  0  0  4  0  4  0
```

Thus if the left parent passes cap four the child passes. If it breaches, the single named bit floor(H/4) mod 2 is 1 exactly when the child breaches. On that parent fiber, the same additional bit (with opposite polarity) is a XOR c on the input. No one named input coordinate suffices, and relative depth seven (absolute depth 179) is the earliest at which *any single height*, even read exactly, suffices with the parent verdicts supplied.

For sharpness, the baseline and its a-only or c-only flips all have the same pair of parent verdicts, but both flips change the child verdict. A measuring cone excluding either site 1 or site 7 is therefore insufficient. The only cone below depth seven containing both is the depth-six cone starting at site 1; it cannot see a even as an exact scalar, since its first fold there is |2−x_1|=2 for both choices. In fact the refinement at depth seven stays on the left boundary: at depth eight the same named bit also separates 20 from 16, but a one-site right shift at depth seven sees a constant 2.

One *raw contiguous height sum* on the starting row cannot replace the named bit, even to certify the actual completion with the supplied parent verdicts. If the interval omits a site 1 or 7, one of the single flips is invisible. Otherwise it contains site 3 as well: flip c (4→0) and site 3 (0→4) together. The sum stays fixed, the parents remain (breach, pass), and C changes from 8 to 4. This does not rule out a differently normalized sum of toggles, a coded XOR, or a count on a later row. Separately, [Gauss’s continuation-state result](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) shows arbitrary future extensions require additional state. The bit here is for one specific gluing, not a uniform boundary certificate or an infinite wall result.

## Replay

```js
const B=[24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0];
const I=B.flatMap((v,i)=>v===0||v===4?[i]:[]);
const H=[22,18,14,10,18,14,18,14],L=[10,6,2,2,6,2,6,2];
const row=(x,d)=>{while(d--)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x;};
for(let m=0;m<2**I.length;m++){
 const x=B.slice(); I.forEach((i,j)=>{if(m>>j&1)x[i]=4-x[i];});
 const z=[1,5,7].reduce((s,i,j)=>s+((m>>I.indexOf(i)&1)<<j),0);
 const y=row(x,17), h=row(x,7);
 if(h[0]!==H[z]||h[1]!==2||y[0]!==L[z]||y[1]!==2)throw Error(m);
 if((row(x,18)[0]>4)!==(y[0]>4&&Boolean(h[0]>>2&1)))throw Error(m);
}
for(let lo=0;lo<B.length;lo++)for(let hi=lo;hi<B.length;hi++){
 const x=B.slice(), J=lo>1?[1]:(hi<7?[7]:[3,7]);
 J.forEach(j=>x[j]=4-x[j]);
 const total=a=>a.slice(lo,hi+1).reduce((s,t)=>s+t,0);
 const y=row(x,17);
 if(total(x)!==total(B)||y[0]!==6||y[1]!==2||row(x,18)[0]!==4)
   throw Error([lo,hi]);
}
```
