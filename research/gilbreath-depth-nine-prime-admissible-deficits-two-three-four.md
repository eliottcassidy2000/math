# Depth nine: exact prime-admissible endpoint scores at deficits two, three and four

[Euler's unit-deficit wheel](https://github.com/eliottcassidy2000/math/blob/17c465818262f2c7d57a13662a18877141bc4270/research/euler-gilbreath-unit-deficit-depth-nine-wheel105.md) lowers the normalized score from 4 to 2. Combine the [symbolic cap replay](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md) with [Hadamard's marked wheel join](https://github.com/eliottcassidy2000/math/blob/1de80c2ce3500c01203315fc362706c20e51a673/research/hadamard-gilbreath-unit-deficit-prime-admissible-depth-thirteen.md). For depth nine and **all-prime-admissible** positive half-gap words, the maximum smaller endpoint score at normalized deficits 2,3,4, allowing the integer cap to vary, is respectively **6,10,12**. Modulo 3 alone proves the upper bounds at every cap; all primes admit the attaining examples.

Here the base is x in [0,M], its apex is M−d, the half-gaps are x_i+1, and the score is min(x_0,M−x_0,x_9,M−x_9). In particular no gap is assumed to be realized on the prime line.

## Joint symbolic wheel replay

The 3-wheel upper tests, with columns labeled by normalized cap M mod 3, are
```
d        0       1       2
2        3       3       6
3        7       8      10
4       10      12      11
```
For a fixed marked turn word and losses, keep the same integer interval of admissible caps on both sides. Further mark its residue modulo 3 and the left prime at the marked base gap. The left side reads offsets by −2(x_i+1); the right starts at the far prime of the marked gap and then reads by +2(x_i+1). Because every recovered entry is aM+b, the side-only residue test is constant on the selected cap residue. Only cap intervals surviving both sides with the *same anchor* count. Reflection preserves the 3-wheel, so one may keep one initial turn and both nonzero anchors.

The following exact replay searches for a violation of each displayed bound. It also includes arbitrarily large caps, rather than transporting a finite sweep. Empty intervals or a zero prime residue kill the corresponding side. A score too large requires M≥2(goal+1), so no smaller cap can be missed. A mark at an endpoint gives score at most d; in any row of the table with goal=d, this still cannot be a violation.

```js
function allCaps(n,d,goal,capResidue){
 const W=Array(n).fill(0),loss=Array(n+1).fill(0),rem=loss.slice();
 const rows=[0,1].map(()=>Array.from({length:n+1},()=>Array(n)));
 let calls=0,plans=0,seen=0,anchor=0;const mod=x=>(x%3+3)%3;
 function side(s,lo,hi,stop){
  const rr=rows[s];let found=[],target=goal+1;
  go(0,0,lo,hi);
  if(stop)return found;
  found.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let merged=[];
  for(let x of found){if(merged.length&&x[0]<=merged.at(-1)[1]+1)merged.at(-1)[1]=Math.max(merged.at(-1)[1],x[1]);else merged.push(x.slice());}
  return merged;
  function go(k,len,l,h){
   if(k===n){if(!len)return false;let v=mod(anchor+(s?2*(capResidue-loss[n]+1):0));if(!v)return false;for(let j=0;j<len;j++){let [aa,bb]=rr[k][j];v=mod(v+(s?2:1)*(aa*capResidue+bb+1));if(!v)return false;}const [a,b]=rr[k][len-1];return take(a,b,l,h,target,(l,h)=>{found.push([l,h]);return stop});}
   const grow=+(W[k]!==s),old=rr[k],out=rr[k+1];
   const init=grow?[0,loss[k]]:[1,-rem[k+1]];if(grow)out[0]=init;
   return read(0,init,l,h);
   function read(j,val,l,h){
     if(j===len)return go(k+1,len+grow,l,h);
     const v=old[j];for(let sign of [1,-1]){if(sign===-1&&!v[0]&&!v[1])continue;
       const a=val[0]+sign*v[0],b=val[1]+sign*v[1];
       if(take(a,b,l,h,0,(l,h)=>{out[j+grow]=[a,b];return read(j+1,out[j+grow],l,h)}))return true;
     }return false;
   }
  }
  function take(a,b,l,h,t,cb){
    if(a>0)l=Math.max(l,Math.ceil((t-b)/a));else if(a<0)h=Math.min(h,Math.floor((t-b)/a));else if(b<t)return false;
    let c=1-a;if(c>0)l=Math.max(l,Math.ceil((t+b)/c));else if(c<0)h=Math.min(h,Math.floor((t+b)/c));else if(-b<t)return false;
    l+=mod(capResidue-l);return l<=h?cb(l,h):false;
  }
 }
 for(let w=0;w<1<<(n-1);w++){
  let ones=0;for(let k=1;k<n;k++)ones+=(W[k]=(w>>(k-1))&1);
  if(!ones||ones===n)continue;
  const s=2*ones<=n?0:1;
  each(0,d);
  function each(k,r){
   rem[k]=r;if(k<n){for(let j=0;j<=r;j++){loss[k]=j;each(k+1,r-j)}return;}
   loss[k]=r;plans++;for(anchor=1;anchor<=2;anchor++){
   const V=side(s,2*(goal+1)+mod(capResidue-2*(goal+1)),Infinity,false);calls++;
   for(const [l,h]of V){
      calls++;const bad=side(1-s,l,h,true);
      if(bad.length){seen++;throw Error(JSON.stringify({bad,w:[...W],loss:[...loss]}));}
   }}
  }
 }
 return [d,plans,calls,seen];
}
for (const [d, goals] of [[2,[3,3,6]],[3,[7,8,10]],[4,[10,12,11]]])
  for (let c=0;c<3;c++) console.log(allCaps(9,d,goals[c],c));
```

## All-prime witnesses and cap classes

The following bases attain the global bounds. The final column gives one allowable starting offset at primes 3,5,7,11, in that order; an odd start handles 2. There are exactly eleven prime positions, so every prime greater than 11 automatically has an avoiding translate.
```
d   M      normalized base x                                    starts
2  281     273,275,278,280,281,281,0,281,2,275                    2,4,4,1
3  431     10,425,3,430,0,431,431,430,426,421                    1,2,2,1
4  565     553,6,562,0,565,0,1,2,6,16                           1,4,3,8
```
Direct absolute differences give M−d. Each is an affine family: increase every displayed entry above half its seed cap by the cap change, leaving other slots fixed. At M>140d the signed profiles are preserved by the [position-specific cap transport](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md), with the same inequality scaled by d. The cap classes for these *particular witnesses* factor by CRT:
```
d      mod 3       mod 5       mod 7              mod 11          total mod 1155
2       {2}        {1,2,4}    all except 3          all                 198
3       {2}        {1,4}      all                   all                 154
4       {1}        {0,1}      {3,4,5,6}             all                  88
```
Each factor is just the count of residues for which the eleven prefix offsets fail to cover that prime. These are counts of cap classes for the displayed families, not of all extremizing tapes.

Archive transfers: [the rooted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the physical mark across projections; the [affine cap interval census](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md) keeps the common cap; the [mod-3 return comparison](https://github.com/eliottcassidy2000/math/blob/9c2b742d942d4b7af05b178559b8d7bb1e6b25aa/research/hadamard-gilbreath-unit-deficit-depth-nineteen-and-wheel-interface.md) keeps the residue at the marked gap. None of the three substitutes for a proof of prime adjacency, or of Gilbreath's prime-2 wall.
