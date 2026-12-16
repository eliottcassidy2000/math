# Effective exceptional-prime bound for three pure mixed-mask pairs

The [mixed-mask stem theorem](https://github.com/eliottcassidy2000/math/blob/530ed16eafde3d01eb8873d0e17a1be053eede13/research/gilbreath-mixed-pair-stem-exact-half-leading-constant.md) excludes three disjoint pure forbidden pairs over Q and hence for all but finitely many primes. Here the exceptional primes are **at most 28,672**, with no unspecified bad-prime set. A direct modular check through **127** finds the eight required words precisely at
```
13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 61, 73.
```
The test concerns one wheel with freely chosen protected holes. It is not a claim that the original unextended prefix can supply those holes. The full list between 127 and the effective bound is not yet certified.

## A cross pair anchors the denominator

Let a full branch have nonzero slots ju for 1≤j≤8, and an alternating branch ju+oC for 1≤j≤4 and o∈{0,−1}. Six footprints are in three two-element groups. A valid configuration must realize all eight words selecting exactly one endpoint per group; in particular every cross-group pair of footprints shares at least two distinct addresses. Work modulo a prime p>28,672.

First suppose C≠0 and normalize it to one. If one cross-group pair has two independent coincidence equations
```
j u − k v = h,     J u − K v = H
```
with h,H in {0,±1}, lift those roots by Cramer's rule. Their positive common denominator D is at most 64, and their signed numerators have magnitude at most 16. Every other endpoint shares an address with one of the anchors, since one anchor lies in a different group. Lift its slope using one such equation. All six lifted slopes have the form n/(Dk) with |n|≤8·16+64=192 and 1≤k≤8 (the anchors themselves use k=1).

Comparing two slots or comparing against the seam amounts to asking whether an integer of the form
```
j n k' − j' n' k + (o−o') D k k'
```
vanishes. Its magnitude is at most 2·8·192·8+64·64=28,672. All denominators are units mod p. Thus equality of every slot label and of the seam modulo p is **equivalent** to equality in the rational lift. The rational census in the cited mixed-mask theorem rules out the eight words. This preserves the whole coincidence relation, not just the equalities chosen for the anchor.

## The homogeneous cases cost fewer digits

If C≠0 but no two equations in any cross-group pair are independent, all actual cross-group coincidences are homogeneous in u,v. Indeed each pair has at least two distinct shared addresses. Two proportional rows with nonzero right-hand side in {±1} must be equal or negatives modulo p. Negation is impossible for coefficients of magnitudes 1 through 8 and p>16; equality gives the same indices and the same ordered offsets because their signed offset difference is nonzero. This gives only one shared address. A homogeneous and a nonhomogeneous row cannot be proportional and consistent. Hence in this case cross coincidences preserve the offset labels. When C=0, collapse offsets to zero from the start.

Some slope is nonzero, since zero slopes alone cannot give eight words. Normalize its slope to one and call it the first anchor. Pick one cross-group neighbor as second anchor, lifting its slope to j/k with indices at most eight. As before, every other slope follows from a single coincidence with one of those two anchors. Using the common denominator factor k, each slope now has numerator of magnitude at most 64 and an extra divisor at most eight. The same-offset comparison numerator has magnitude at most 8,192, already below p. In C=0 this preserves all address coincidences. With nonzero filler retain the formal pair (rational slope contribution, offset), and compare only within one offset band, as in the rational census. Each desired witness is common to endpoints in three separate groups and has the same offset label there. Any forbidden extra membership can be checked against a chosen endpoint in a *different* group, so preserving cross-group coincidences suffices to preserve all eight words. The rational census excludes both homogeneous cases.

## Archive connections and replay scope

The [marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) motivates retaining denominators rather than just rational ranks. The [two-point bad-prime ladder](https://github.com/eliottcassidy2000/math/commit/34b7b0bb77572b405bec0ff6c202671899a1ac33) separates rank from its exceptional moduli; the [single-lift runner check](https://github.com/eliottcassidy2000/math/commit/21d7cf7668c7745ab593e156d3b7e8a75fb93db7) motivates bounding rational residuals before reducing; the [double-lift shape audit](https://github.com/eliottcassidy2000/math/commit/6e489380cd013acd26c05765b8e99c340cb9e18e) motivates preserving the entire equality pattern rather than one match. None of those applications or conjectures is assumed here.

The replay below is the small modular check, not the rational census. It keeps one representative per footprint since each endpoint has a distinct membership word. No candidate footprint can have fewer than four nonseam addresses. It tests all cross neighbors, all pairs of common neighbors, and both partners. The eight projected incidence words are both necessary and sufficient when the eight protected holes can be chosen freely.

```js

function check(p,C){
 let V=[],seen=new Set;
 const mod=x=>(x+p)%p;
 for(let t=0;t<2;t++)for(let u=0;u<p;u++){
  const S=[...new Set((t?[1,2,3,4].flatMap(j=>[mod(j*u),mod(j*u-C)]):[1,2,3,4,5,6,7,8].map(j=>mod(j*u))).filter(Boolean))].sort((a,b)=>a-b);
  if(S.length<4||seen.has(S.join()))continue;seen.add(S.join());
  V.push({t,u,S,B:S.reduce((z,x)=>z|(1n<<BigInt(x)),0n)});
 }
 const n=V.length,N=Array.from({length:n},()=>new Uint8Array(n)),R=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let h=V[i].B&V[j].B;if(h&&(h&(h-1n))){N[i][j]=N[j][i]=1;R[i].push(j);R[j].push(i)}}
 for(let a=0;a<n;a++)for(const b of R[a]){
  if(b<a)continue;
  const L=R[a].filter(c=>N[b][c]);
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
   const c=L[i],d=L[j];
   const X=R[b].filter(e=>e!==a&&e!==c&&e!==d&&N[c][e]&&N[d][e]);
   const Y=R[a].filter(f=>f!==b&&f!==c&&f!==d&&N[c][f]&&N[d][f]);
   for(const e of X)for(const f of Y)if(N[e][f]){
    const B=[a,e,b,f,c,d].map(j=>V[j].B);
    let ok=true;
    for(let w=0;w<8;w++){
     let z=(1n<<BigInt(p))-1n;
     for(let k=0;k<3;k++){let l=(w>>k)&1;z&=B[2*k+l]&~B[2*k+(l^1)];if(!z)break;}
     if(!z){ok=false;break;}
    }
    if(ok)return [a,e,b,f,c,d].map(j=>[V[j].t,V[j].u]);
   }
  }
 }
 return null;
}
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
function upto(L){const ans=[];for(let p=11;p<=L;p+=2)if(prime(p)){const W=[check(p,0),check(p,1)];if(W.some(Boolean))ans.push([p,...W]);}return ans}

if(upto(127).map(x=>x[0]).join()!=="13,17,19,23,29,31,37,41,43,47,61,73")throw Error("small-wheel list");
```
