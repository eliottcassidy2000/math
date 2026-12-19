# Width three has the binary-feeder deadline at every integer cap

For the fixed constant-one moving boundary, at width three and entrance cap H≥2 the exact universal cooling time is
```
H odd:  2(H−1).
H even: 2(H−1)+1.
```
Thus nonbinary feeders do not beat the [binary-feeder prediction](https://github.com/eliottcassidy2000/abstract-structures/blob/cbba4d8b0c94f4493d6a0c64adc424689222b569/abstract-concepts/gilbreath-fixed-synchronizer-binary-feeder-optimum.md) at this width, uniformly in H. Separately, exact cap-three trace deduplication extends the finite width census through 16.

## The four-step two-height drop

Write the state after a push as (a,b,c), using the same-time left neighbor and previous-time entry: a←|1−a|, then b←|a−b|, then c←|b−c|. If all heights start at most H≥2, a₂≤H−1 and b₂≤H−1. Indeed b₂ could equal H only if b₁=H and a₂=0. But b₁=H would require a₁=0 and initial b=H because a₁≤H−1, and a₁=0 forces a₂=1. Apply this two-slot fact twice to conclude a₄,b₄≤H−2 for H≥3.

We show c₄≤H−2 as well for H≥3. Check integer caps 3 through 12 directly below. For H≥13, a₃≤H−2 and b₂≤H−1 imply b₃≤H−1.
* If b₃=H−1, then necessarily a₃=0 and b₂=H−1. Thus a₄=1 and b₄=H−2. Since 0≤c₃≤H, the last fold gives c₄≤max(H−2,2)=H−2.
* Otherwise b₃,b₄≤H−2. When b₃+b₄≥2, the last two folds suffice. Either c drops into [0,H−2] in those two steps and stays there, or while it remains above that threshold each fold is subtraction of the full feeder value. If initial a≥6, then a₄=a−4≥2 and b₃+b₄≥a₄. If initial a≤5 but initial b≥12, the first four a-values sum to at most 10, so none of the four b-folds can reverse and b₄≥2.
* It remains to take initial a≤5,b≤11. Then all four feeder values b₁,…,b₄ are at most 11≤H−2. Their sum is at least two, checked on this fixed 72-point rectangle below; the same subtraction argument uses all four folds.

So four pushes lower the top cap by two. Iterate down to H=1 or H=2; width three at cap two needs at most three pushes (also checked below). Equality for every H is realized by (0,1,H): its binary feeder has pulses at times 3,4 modulo 4, and the final slot needs exactly H−1 pulses.

```js
const step=v=>{let x=1;return v.map(y=>x=Math.abs(x-y));};
for(let H=2;H<=12;H++)for(let a=0;a<=H;a++)for(let b=0;b<=H;b++)for(let c=0;c<=H;c++){
 let v=[a,b,c];for(let t=0;t<(H===2?3:4);t++)v=step(v);
 if(Math.max(...v)>(H===2?1:H-2))throw Error("small box");
}
for(let a=0;a<=5;a++)for(let b=0;b<=11;b++){
 let sum=0,v=[a,b];for(let t=0;t<4;t++){v=step(v);sum+=v[1];}
 if(sum<2)throw Error("small feeder");
}
```

## Independent wider cap-three census

Instead of enumerating full initial tuples, retain the **distinct finite time traces** of the current feeder. Appending a slot depends only on its own initial height and that trace. Thus the distinct-trace quotient is exact, even for nonbinary feeders. The trace horizon 32 suffices because the general width-16 bound is n(H−1)=32. In widths 12–16 the census is:
```
width:               12      13      14      15      16
distinct traces:  30038   62519  129540  267320  551089
last cooling:        16      16      16      16      32
```
```js
const T=32,H=3;let S=new Set(["1".repeat(T+1)]),out=[];
for(let d=1;d<=16;d++){
 const N=new Set();let top=0;
 for(const s of S)for(let x=0;x<=H;x++){
  let a=x,w=String(x),last=a>1?0:-1;
  for(let t=1;t<=T;t++){a=Math.abs(s.charCodeAt(t)-48-a);w+=String(a);if(a>1)last=t;}
  N.add(w);top=Math.max(top,last+1);
 }
 S=N;if(d>=12)out.push([d,S.size,top]);
}
if(JSON.stringify(out)!=="[[12,30038,16],[13,62519,16],[14,129540,16],[15,267320,16],[16,551089,32]]")throw Error(out);
```

The census concerns synthetic constant-one forcing and says nothing about consecutive-prime availability. The all-width, all-cap integer optimum remains unresolved.
