# Eighteen Frobenius frames for one corrupted pooled sign sum

Use the period-37 quadrilateral clock. As in the [frame-blind ternary report](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md), retain the color and pool the measured signs **independently on each edge**. For a fixed Frobenius-stable set of frames (G), record the number of 1 signs at that color, not the vector of frame-labeled signs. Colors and the set (G) are trusted. One pooled count can be corrupted arbitrarily. This also covers a single error before pooling, since that changes at most one count.

**Sharp thresholds.** Two frames give clean location recovery, six give recovery after one erased pooled symbol, and **eighteen** are necessary and sufficient to correct one wrong pooled symbol. In contrast, six [frame-labeled reads](https://github.com/eliottcassidy2000/math/blob/027f8d80a1eece1209fa3e5897ac643bc93842a2/research/ramanujan-gilbreath-period37-optimal-sign-fault-frames.md) suffice for one wrong sign. Here neither the order of edges nor the frame name on any sign is retained.

For an edge with endpoint mask (m), set
```
W_G(m) = sum_g (-1)^parity(m & g).
```
If the native sign is (b), the pooled count is ((|G|-(-1)^bW_G(m))/2). Thus only equality of signed biases matters for Hamming distance. For a union of whole Frobenius orbits, add their signed bias functions, not their Hamming distances: two nonzero contrasts can cancel. This is a concrete instance of the [pooled-frame atlas distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/315b4f70a8457ad377e0214e83c23fb14014e80a/abstract-concepts/pooled-frame-invariance-versus-relative-drift.md).

The normalized gauge action has exactly one orbit of size 2, five of size 6, and 7,280 of size 18. Enumerate the unions of short orbits to certify that no bank below 18 has distance 3. The two six-orbit leaders 21183 and 21746 have distance 2, and the orbit of mask 18 has distance 3. In its 486 paired bags, 360 have distance 3 and 126 have distance 4. No pooling scheme of this form, regardless of bank size, exceeds distance 3: some competing cycles share one literally identical signed edge at the same color. Among single 18-orbit banks the counts at distances 0,1,2,3 are respectively **836, 594, 4,182, 1,668**. This is a classification of single-orbit banks, not every optimal 18-element bank.

**A different guarantee against shared drift.** Taking the magnitude of the centered count ||G|−2·count| makes it invariant under an arbitrary common sheet switch at every vertex. Of the 7,280 single 18-orbit banks, 2,074 still distinguish locations with one erased magnitude; none corrects one wrong magnitude. Orbit leader 25 gives distance 3 before taking absolute values and distance 2 after. Shared calibration drift and independent read corruption are not interchangeable.

## Exact replay

Append to the [frame-blind JS replay](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md), where B contains 486 paired bags, p is parity, and F is normalized Frobenius. No arithmetic over floating point is needed.

```js
const edges=[];
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)edges.push((1<<i)|(1<<j));
const ei=new Map(edges.map((x,i)=>[x,i]));
const tests=B.map(([A,Z])=>A.map(([,m,b],i)=>[ei.get(m),1-2*b,ei.get(Z[i][1]),1-2*Z[i][2]]));
const histogram=(w,abs=false)=>{
 const H=[0,0,0,0,0];
 for(const test of tests){
   let d=0;
   for(const [i,e,j,f] of test)d+=abs ? Math.abs(w[i])!==Math.abs(w[j]) : e*w[i]!==f*w[j];
   H[d]++;
 }
 return H;
};
const seen=new Uint8Array(1<<17), small=[], counts=[0,0,0,0,0], mags=[0,0,0,0,0];
for(let a=0;a<seen.length;a++)if(!seen[a]){
 const G=[];let h=a;
 do{seen[h]=1;G.push(h);h=F(h);}while(h!==a);
 const w=edges.map(m=>G.reduce((n,h)=>n+1-2*p(m&h),0));
 if(G.length<18){small.push([a,G.length,w]);continue;}
 const H=histogram(w);counts[H.findIndex(x=>x)]++;
 const J=histogram(w,true);mags[J.findIndex(x=>x)]++;
 if(a===18)must(H.join()==="0,0,0,360,126");
 if(a===25)must(H.findIndex(x=>x)===3&&J.findIndex(x=>x)===2);
}
must(small.map(x=>x[1]).sort().join()==="2,6,6,6,6,6");
must(counts.join()==="836,594,4182,1668,0");
must(mags.join()==="2574,2632,2074,0,0");
let erasure=18;
for(let s=1;s<1<<small.length;s++){
 const L=small.filter((_,i)=>s&(1<<i));
 const n=L.reduce((u,[,r])=>u+r,0);
 if(n>=18)continue;
 const H=histogram(edges.map((m,i)=>L.reduce((u,[,,w])=>u+w[i],0)));
 must(H.findIndex(x=>x)<3);
 if(!H[0]&&!H[1])erasure=Math.min(erasure,n);
}
must(erasure===6);
must(B.some(([A,Z])=>A.some((x,i)=>x.join()===Z[i].join())));
```

This is an exact auxiliary-clock coding result, not a theorem on primes.
