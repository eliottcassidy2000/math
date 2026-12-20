# Three root-dependent anchors suffice at every odd prime except 13

[Shannon's four-anchor recipe](https://github.com/eliottcassidy2000/math/blob/e5ad8a5fd48525d4fe42301ebf751056ed58b2fb/research/shannon-one-triangle-elliptic-four-and-seven-anchors.md) may depend on the root count r∈{0,1,3}, while [Hardy's uniform seven-anchor lower bound](https://github.com/eliottcassidy2000/math/blob/5d96970c75b82fc2c53a6901ab535eec245973ad/research/hardy-elliptic-uniform-seven-anchor-minimum.md) requires the same wiring for every input. In the former model three anchors suffice at every odd prime except 13, where four really are needed. This addresses prime field sizes only, not arbitrary odd prime powers.

Use the established one-shore triangle formula. An anchor beating s shore vertices contributes s(p−s)/2 triangles with two shore vertices; an anchor edge i→j contributes the count of colors in S_j but not S_i. Write k for the number of nonzero square values, so a=p−r−2k and |a|≤2√p.

## All primes p≥43

- r=0: use two positive-only anchors and one negative-only anchor. Both positive anchors beat the negative anchor, in a transitive anchor tournament. The triangle excess is 3k(p−k)/2+2(p−k). This is injective in integer k, since an unequal collision would imply 3(p−k−k')=4.
- r=1: use two positive-only anchors and one positive-and-root anchor, ordered so exactly one of the first two beats the third, transitively. The excess is [3k(p−k)+p−2k−1]/2+1.
- r=3: use one active positive-only anchor and two sink anchors. Excess k(p−k)/2 is injective because k is even by full rational 2-torsion, while p is odd. This band is at most p²/8, separated from the other two by Hasse: their quadratic contributions are at least 3p²/8−(3/2)(√p+1/2)²>p²/8.

For r=0 write k=(p−1)/2+y; for r=1 write k=(p−1)/2+z. The excesses after subtracting 3(p²−1)/8 are respectively p+1−(y+3y²)/2 and 1+(z−3z²)/2. The second is injective (an unequal collision would require z+z'=1/3). Across the two cases a collision would give

    (y+z)[3(y−z)+1]=2p.

Hasse gives |y|≤√p+1/2 and |z|≤√p. Both factors have absolute value strictly less than p for p≥43. Since p is prime, their product cannot be 2p. This is why the argument does not automatically extend to prime powers.

## Small fields and the obstruction at 13

Masks are positive=1, root=2, negative=4. With anchors ordered 0,1,2, orientation code o reverses the default arcs 01,02,12 at its respective set bits. For each listed prime the entries are recipes in r order 0,1,3; they separate even the Hasse-admissible superset (including even k for r=3).
    
    3: [[[1,1,4],0],[[1,1,3],3],[[0,0,0],2]]
    5: [[[0,0,1],0],[[1,1,4],3],[[0,0,1],3]]
    7: [[[1,1,4],0],[[0,0,1],0],[[0,0,1],3]]
    11: [[[1,1,4],0],[[1,1,3],3],[[0,0,1],0]]
    17: [[[1,1,4],0],[[1,1,3],0],[[0,0,1],0]]
    19: [[[1,1,4],0],[[1,1,3],0],[[0,0,1],0]]
    23: [[[1,1,4],0],[[1,1,3],3],[[0,0,1],0]]
    29: [[[1,1,4],0],[[1,1,3],3],[[0,0,1],0]]
    31: [[[1,1,4],0],[[1,1,3],6],[[0,0,1],0]]
    37: [[[1,1,4],0],[[1,1,3],0],[[0,0,1],0]]
    41: [[[1,1,4],0],[[1,1,3],3],[[0,0,1],0]]

Over F13 the actual smooth short-model k sets are {3,...,10}, {3,...,9}, and {2,4,6,8}. The following certificate enumerates all 960 size-three mask/orientation choices in each class, including the internal anchor triangle. None can separate the three cases, even when the encoder knows r. Adding dominated sink anchors pads any smaller recipe without changing its triangle count, so the same obstruction rules out fewer anchors. Shannon's four-anchor recipe handles F13.

~~~js
const q=13,sq=new Set(Array.from({length:q},(_,i)=>i*i%q));
const ks=Array.from({length:4},()=>new Set());
for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  if((4*a**3+27*b*b)%q===0)continue;
  let k=0,r=0;
  for(let x=0;x<q;x++){
    const v=(x**3+a*x+b)%q;
    if(!v)r++;else if(sq.has(v))k++;
  }
  ks[r].add(k);
}
const vals=r=>{
  const result=new Map();
  for(let a=0;a<8;a++)for(let b=a;b<8;b++)for(let c=b;c<8;c++)
    for(let o=0;o<8;o++){
      let f=new Set(),mask=[a,b,c];
      for(const k of ks[r]){
        const w=[k,r,q-k-r];
        const count=m=>w.reduce((s,v,i)=>s+(((m>>i)&1)*v),0);
        let t=(o===2||o===5)?1:0,j=0;
        for(const u of mask){let z=count(u);t+=z*(q-z)/2;}
        for(let i=0;i<3;i++)for(let h=i+1;h<3;h++,j++)
          t+=count((o>>j)&1?mask[i]&~mask[h]:mask[h]&~mask[i]);
        f.add(t);
      }
      if(f.size===ks[r].size)result.set([...f].sort((a,b)=>a-b).join(),f);
    }
  return [...result.values()];
};
const [A,B,C]=[0,1,3].map(vals),disjoint=(x,y)=>[...x].every(v=>!y.has(v));
if(A.length!==1||B.length!==9||C.length!==80)throw Error("census");
if(A.some(a=>B.some(b=>disjoint(a,b)&&C.some(c=>disjoint(a,c)&&disjoint(b,c)))))
  throw Error("three anchors suffice at 13");
~~~

These are local point-count encodings, not global rank claims.
