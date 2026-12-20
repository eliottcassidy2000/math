# Five field-dependent color-local anchors suffice over all odd prime fields

[Euler's finite census](https://github.com/eliottcassidy2000/math/blob/df4b0005dbc028dcbffff353e7a9513b59fbfd0c/research/euler-elliptic-field-dependent-anchor-census.md) found that five are necessary at F7. Here is a single five-anchor recipe at every prime p≥89, and a finite replay below that cutoff. Thus five are exactly the worst-case number when the wiring may depend on field size but not on the curve's trace or root count.

Put transitive anchors 0→1→2→3→4 (and all forward arcs) above a regular tournament on the q field sites. The masks for positive, negative and zero are respectively 0,13,19; bit j says anchor j beats the site. Write k,l,r for the color counts and t=k−l for the negative trace. The Hamming distances are 3,3,4 and the directed cut counts into the three masks are 0,2,2. Thus if C is the cyclic triangle count after subtracting both internal baselines,

    2C = 3kl+3kr+4lr+4l+4r,
    24C−9q²−24q = −(3t+r+4)²+24rq−32r(r−1)+16.

For fixed r in {0,1,3} the possible opposite roots of the square cannot both occur: that would require 3(t+t')=−2(r+4). The r=3 band is above the other two for q≥89. Its lower bound is 36q−84√q−225, since |3t+7|≤6√q+7; the other bands have upper bound 24q+16.

A collision between r=0 and r=1 requires Y²−X²=24q, where X=3t+4 and Y=3t'+5 are both odd. The two factors (Y−X)/2 and (Y+X)/2 have product 6q and each has absolute value at most 6√q+9/2. For prime q≥89 neither can be divisible by q, contradiction. The same proof works for q=p^(2m+1)≥89 and p≥47: both factors are too small for valuation m+1. The even extensions and small-characteristic towers are separate.

The replay checks the entire small-prime Hasse menu. When r=3, the group has full rational 2-torsion and 4 divides 1+2k+r, so k is even.
```js
const changes={3:[0,4,20],5:[0,4,26],7:[0,8,19],11:[0,8,19],17:[0,11,23],23:[0,11,20],29:[0,11,14],53:[0,11,29],67:[0,11,15]};
const pop=x=>x.toString(2).replaceAll("0","").length;
const g=x=>[0,1,2,3,4].reduce((s,j)=>s+(x>>j&1?j:0),0)-pop(x)*(pop(x)-1)/2;
for(let q=3;q<89;q+=2){
  if(Array.from({length:q-2},(_,i)=>i+2).some(i=>i*i<=q&&q%i===0))continue;
  const [P,M,Z]=changes[q]??[0,13,19],S=new Set;
  for(const r of [0,1,3])for(let k=0;k<=q-r;k++){
    const l=q-r-k,t=k-l;
    if(t*t>4*q||(r===3&&k%2))continue;
    const v=pop(P^M)*k*l+pop(P^Z)*k*r+pop(M^Z)*l*r+2*(g(P)*k+g(M)*l+g(Z)*r);
    if(S.has(v))throw Error([q,r,k,v]);
    S.add(v);
  }
}
```
