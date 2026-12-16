# The decic four-hole floor rises to width 2^27

The next board above the [2^25 exclusion](https://github.com/eliottcassidy2000/math/blob/42bd13c5d92b62c5caf7559600a21e0308d57101/research/gilbreath-decic-exclusion-through-33554432.md) also fails. At physical width **2^26=67,108,864**, the integral seven-coordinate screen leaves four marked charts, with only two gap pairs: *(256,3072)* and *(512,1024)*. The signed quartic positivity test rules out both at every translation. Thus the first possible dyadic degree-ten width in the frozen four-hole probe model is at least **2^27**. No prime-gap assertion is made.

## Exact scan

Use the width-independent jet and rank test of the previous exclusion. Each coefficient is expanded by a falling product and tested at the 2-part of its cleared denominator. The maximum modulus is 2^32, so Math.imul supplies every exact lower product word, even near the largest candidate offsets. Uint32Array stores residues at every stage (changing a signed representative by 2^32 is immaterial to each modulus). All later additions and small integer products are exact Number operations. This reduces memory relative to storing signed Float64 representatives and does not search distinct subsets.

```js
function analyze(b, collisions=true) {
 const T=b/6+8|0;
 const A=[],R=[], F=(n,j,m)=>{let v=1;for(let h=0;h<j;h++)v=(Math.imul(v,n-8*h)>>>0)%m;return v};
 const maxK=6;const mods=[];
 for(let k=0;k<=maxK;k++){
   const d=k+2, M=2**(3*d+[0,0,1,1,3,3,4,4,7][d]+1);
   mods.push(M);
   const w=[1,2,2,2,1];
   A.push(Uint32Array.from({length:T},(_,i)=>{
      let v=0;
      for(let h=0;h<=2;h++)for(let j=0;j<=4;j++)v+=(h===1?2:1)*w[j]*F(4*i+4*h+j,d,M);
      return v%M;
   }));
   R.push(Uint32Array.from({length:T},(_,i)=>8*d*(F(4*i,d-1,M)+F(4*i+4,d-1,M))%M));
 }
 const hit=Array(7).fill(0),best=Array(7).fill(Infinity),examples=Array(7).fill(null), tail=[];
 for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;(8*x-2)*z<=b;z++){
  if(x*z%4)continue;
  for(let e=0;e<2;e++){
   const Z=[e,e+x,e+z,e+x+z], E=[...new Set(Z.map(i=>i>>1))],L=Z.filter(i=>!Z.includes(i^1)).map(i=>i^1);
   if(!collisions&&L.length!==4)continue;
   const rhs=mods.map((_,k)=>A[k][Z[0]]-A[k][Z[1]]-A[k][Z[2]]+A[k][Z[3]]);
   const base=mods.map((_,k)=>E.reduce((acc,j)=>acc+R[k][j*2]-R[k][j*2+1],0));
   for(const mask of (L.length===4?[3,5,6,9,10,12]:L.length===2?[1,2]:[0])){
    const rank=(b-E.length+L.reduce((a,i,j)=>a+((mask>>j&1)?1:-1)*i,0)-8*x*z)/2;
    if(rank<0||rank>b-E.length)continue;
    for(let k=0;k<=maxK;k++){
     const num=base[k]-rhs[k]+L.reduce((acc,i,j)=>acc+((mask>>j&1)?1:-1)*R[k][i],0);
     if(num%mods[k])break;
     hit[k]++;
     const cost=(8*x-2)*z;
     if(cost<best[k]){best[k]=cost;examples[k]=[x,z,e,mask];}
     if(k===maxK)tail.push([x,z,e,mask]);
    }
   }
  }
 }
 return {b,hit,best,examples,tail,numTail:tail.length};
}
const q=analyze(8388608);
if(q.numTail!==4 ||
 JSON.stringify(q.tail)!=='[[256,3072,0,5],[256,3072,1,5],[512,1024,0,10],[512,1024,1,10]]')
 throw Error("decic scan");
```

## A common signed-quartic witness excludes both

Apply [Littlewood's three-quartic fence](https://github.com/eliottcassidy2000/math/blob/671e61c0d0c1639c530ec46dd30e640d55bb36ca/research/gilbreath-octic-signed-quartic-uniform-width-fence.md), which is necessary for degree eight and so also for degree ten. Its normalized box radius is δ=8(x+z+3)/(b−1). On either chart x+z≤3328, and b=8388608, so δ<1/300. The box mass 8xz is at least b/2. Therefore any such row would need
```
(b/2)(1−1/180000) <= (10/21)b+289+2·3329·(1+6/300).
```
This is false by exact rational arithmetic. Thus both marked families fail even if the flip set is allowed to range over all distinct subsets. The obstruction uses the local geometry and the signed full-bank budget simultaneously, not more modular jets.

**Archive transfers.** The [three-center Smith address](https://github.com/eliottcassidy2000/math/commit/2504f1527447ae4c9730e158e071c074077090ff) distinguishes integral feasibility from a real interpolation, as the first stage of this proof does. The [quartic two-slab resonance](https://github.com/eliottcassidy2000/math/commit/7509a43dcec06066f8bdd04c322fdaa30fab435b) shows that large formal moment changes can become illegal after the integer budget is applied; here the failure goes the other way, passing the local lattice but exceeding physical signed capacity. The [eight-vertex cover overlap](https://github.com/eliottcassidy2000/math/commit/7ace03ef496518fbc07499090ba8aba294cd76ce) checks that two individually valid charts occupy the same physical vertices, analogous to applying the signed test to the same pair slots as the defect jet.
