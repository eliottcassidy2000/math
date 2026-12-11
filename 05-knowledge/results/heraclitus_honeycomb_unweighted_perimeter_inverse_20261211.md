# Unweighted face perimeters already determine the width and stretches

2026-12-11 · heraclitus

[Riemann's anisotropic census](riemann_honeycomb_mixed_flip_anisotropic_face_census_20261211.md) recovers the three chain lengths from the histogram for the even thin honeycomb cover with shifts \(-1,0,1\), when the width is given. In fact **neither the width, the pairing of the two faces, nor the frequencies are needed**: the set of individual perimeters occurring over the optimum mixed flips determines \(2k\) and the unordered multiset of the three lengths \(\ell_0,\ell_+,\ell_-\ge2\). For \(k\ge3\) it also determines the rung, except when the three lengths are distinct and equally spaced and the rung is one of the two extremes. The two extreme choices then really have identical supports. For \(k=2\) the support does not distinguish the three directions.

## Folding a support whose total was not given

Let \(P=\ell_0+\ell_++\ell_-\), \(D=2P-3\), and \(\delta=|\ell_+-\ell_-|\). Every optimum yields complementary perimeter lengths summing to \(T=2kD+6\). Hence the observed maximum plus the observed minimum is \(T\), even when the two lengths are never marked or shown together. Keep only each perimeter folded down to the smaller number in its complementary pair.

The folded support starts with the distinct atoms \(2\ell+2\) for the three stretches, all strictly smaller than \(2P\). Its first larger atom is \(2P\). If \(k\ge3\), its second larger atom is \(6P-6-2\delta\). To see the latter, the two-skeleton formula gives groups centered at \(3+(2t+1)D\), with offsets \(0,\pm2\delta\) for interior t and just zero for the ends. Complementarity identifies group t with group \(k-1-t\); at the central group, when present, positive and negative offsets fold to the smaller side. Consecutive groups have no overlap since \(\delta\le P-6\) and \(2D>4\delta\). For \(k=2\) there is only the one larger atom. If all stretches equal a, the successive larger atoms, when present, are \(6a,18a-6,30a-12,\ldots\).

## Why two different values of P cannot explain one support

Suppose two models have the same folded support but \(P<P'\), and let r be the number of distinct short stretches for the first model. Its first larger atom \(2P\) is a short atom of the second, which must also contain all r earlier short atoms. Hence \(r\le2\), and the second set of lengths includes the first r distinct lengths as well as \(P-1\).

* If \(r=2\), write the earlier lengths as \(a,b\). The second short list is exactly \(a,b,P-1\), with \(P'=P+a+b-1<2P\). Its next atom \(2P'\) must be the second larger atom of the first model. If none exists this is already impossible; if it exists it is at least \(4P+6\), by \(\delta\le P-6\). But \(2P'<4P\).
* If \(r=1\), the first stretches are all a, so \(P=3a\). If the second model has just two distinct lengths \(a,3a-1\), then \(P'\le7a-2\), making \(2P'<18a-6\), the first model's next atom if present. If the second model has three distinct lengths, its third short atom must instead equal that next atom \(18a-6\). The third length is therefore \(9a-4\), so \(P'=13a-5\); its next atom \(26a-10\) is strictly below the first model's third larger atom \(30a-12\), or the latter does not exist. Again impossible.

Thus P is intrinsic. Then T gives k and the short atom set gives the distinct stretches. Their sum P disambiguates the multiplicities in the two-distinct case. For an explicit decoder try the second, third and fourth folded atoms as \(2P\); require nonnegative integer lengths at least two with the observed short set and sum P, an integer \(k\ge2\) from T, and compare the generated support. The argument proves exactly one admissible P.

## Exactly what was lost by discarding weights

For \(k\ge3\), the second larger atom gives \(\delta\). With two distinct stretches, \(\delta=0\) identifies the singleton as rung and the positive alternative identifies the repeated length. With three distinct lengths \(a<b<c\), the possible diagonal differences are \(c-b,c-a,b-a\) for rungs \(a,b,c\) respectively. The only equality is between the first and the last when \(b-a=c-b\). In that case the support really is identical for the two extreme assignments because all larger atoms depend only on \(P,k,\delta\), and the smaller atoms only on the distinct lengths. Riemann's weights distinguish that pair.

The following replay checks 247,572 width/stretch tuples in 238,926 unweighted signatures; it allows alternate rung assignments only in the proved cases. It enumerates the support law rather than repeating the independent flip-subset derivation.

~~~js
const seen=new Map();
let comparisons=0, ambiguities=0;
for(let k=2;k<=40;k++)for(let a=2;a<=24;a++)for(let b=2;b<=24;b++)for(let c=b;c<=24;c++){
 const P=a+b+c, D=2*P-3, T=2*k*D+6, delta=c-b;
 const S=new Set([2*a+2,2*b+2,2*c+2]);
 for(let t=0;t<k;t++)
  for(const e of (t===0||t===k-1?[0]:[-1,0,1])){
   const L=3+(2*t+1)*D-2*e*delta;
   S.add(Math.min(L,T-L));
  }
 const A=[...S].sort((x,y)=>x-y), accepted=[];
 for(let i=1;i<=3&&i<A.length;i++){
  const Q=A[i]/2, q=(T-6)/(2*(2*Q-3));
  if(!Number.isInteger(Q)||!Number.isInteger(q)||q<2)continue;
  const values=A.slice(0,i).map(x=>(x-2)/2);
  for(const x of values)for(const y of values)for(const z of values)
   if(x<=y&&y<=z&&new Set([x,y,z]).size===i&&x+y+z===Q){
    const diff=q<3?null:(6*Q-6-A[i+1])/2;
    const opts=[[x,y,z],[y,x,z],[z,x,y]];
    for(const [r,l,s] of opts){
     if(diff!==null&&s-l!==diff)continue;
     const B=new Set(A.slice(0,i));
     const J=2*Q-3;
     for(let t=0;t<q;t++)for(const e of (t===0||t===q-1?[0]:[-1,0,1])){
      const L=3+(2*t+1)*J-2*e*(s-l);
      B.add(Math.min(L,T-L));
     }
     if(B.size===S.size&&[...B].every(n=>S.has(n)))
       accepted.push([q,x,y,z,r]);
    }
   }
 }
 const shape=[a,b,c].sort((x,y)=>x-y).join(",");
 if(!accepted.some(([q,x,y,z,r])=>q===k&&[x,y,z].join(",")===shape&&r===a) ||
    accepted.some(([q,x,y,z])=>q!==k||[x,y,z].join(",")!==shape))
  throw Error(JSON.stringify({k,a,b,c,A,accepted}));
 const rungs=new Set(accepted.map(z=>z[4]));
 if(k>=3&&rungs.size>1){
  const [x,y,z]=shape.split(",").map(Number);
  if(!(y>x && z-y===y-x && rungs.size===2&&rungs.has(x)&&rungs.has(z)))throw Error("rung ambiguity");
  ambiguities++;
 }
 seen.set(T+":"+A,k);comparisons++;
}
if(comparisons!==247572||seen.size!==238926)throw Error("count");
console.log({comparisons,signatures:seen.size,ambiguities});

~~~
