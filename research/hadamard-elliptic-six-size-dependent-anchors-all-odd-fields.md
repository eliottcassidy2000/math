# Six field-size-dependent anchors suffice over all odd finite fields

Five are sufficient over every odd prime field by [the prime product fence](https://github.com/eliottcassidy2000/math/blob/002fea62a86ec0a0f77815681a49fad477e87ec3/research/hadamard-elliptic-five-field-dependent-anchors-all-primes.md), where one collision factors as 6p. The following recipe gives six over **every** odd prime power, including squares and small characteristic. It leaves the all-prime-power optimum at five or six.

Over a regular q-point shore use a fixed transitive tournament on six anchors (all arrows go toward the larger index), but choose its three color masks from the following four rows according to q. Masks are positive, negative, zero, with bit j denoting that anchor j beats vertices of that color.

    i=0: (4,17,43)
    i=1: (0,11,55)
    i=2: (2,27,45)
    i=3: (0,11,61)

Distances are 3,5,4 in the order positive–negative, positive–zero, negative–zero. If g counts the anchor edges entering a mask, the differences from the negative mask are −1 and i. Write t=k−l for minus the signed trace, with k,l the nonzero color counts, and r in {0,1,3} for the number of roots. For cyclic triangles above both baselines, the five-coefficient formula, after subtracting the known field-size constant and rescaling, gives these three quantities:

    G0(t) = −3t²−4t
    G1(t) = 12q−3t²−2t+8i−11
    G3(t) = 36q−3t²+2t+24i−123.

Within a root class no distinct integers collide: their sum would have to be respectively −4/3, −2/3 or 2/3. For q≥17, the three-root band is separate: its Hasse lower bound 24q−4√q−123 exceeds the upper bounds 1 and 12q+13+1/3 for the first two bands.

Put m=floor(√q) and d=q−m². Since r=1, t is even, so t lies between −2m and 2m. For t≤0 the one-root band is at least min(12q,12d+4m)+8i−11, which is >1. For 0≤t≤2m−2 it is at least 12d+20m+8i−19>1. Only t=2m can collide with the root-free band. Its candidate output values, as i runs from 0 to 3, are four consecutive terms 8 apart. If all four collided, the odd squares (3t'+2)²=4−3G0(t') of four root-free rivals would form an increasing progression with step 24. There is no such progression: the only odd squares separated by 24 are (1,25) and (25,49), by factoring their difference. At least one mask row works. The row can be chosen from q alone by testing the four candidate values against the root-free Hasse menu; it uses no curve-specific data.

At q<17 choose the masks in the verified table below. The sixth anchor is a transitive sink: its bit is absent from every color mask. The small menu uses the necessary full-rational-2-torsion condition k even at r=3.

```js
const recipes=[[4,17,43],[0,11,55],[2,27,45],[0,11,61]], small={"3":[0,4,20],"5":[0,4,26],"7":[0,8,19],"9":[0,8,20],"11":[0,8,19],"13":[0,13,18],"15":[0,11,14]};
const pop=s=>s.toString(2).replaceAll("0","").length;
const g=s=>[0,1,2,3,4,5].reduce((v,i)=>v+((s>>i&1)?i:0),0)-pop(s)*(pop(s)-1)/2;
for(let i=0;i<4;i++){
  const [P,M,Z]=recipes[i];
  if([P^M,P^Z,M^Z].map(pop).join()!=="3,5,4"||g(P)-g(M)!==-1||g(Z)-g(M)!==i)throw Error(i);
}
for(const [q0,[P,M,Z]] of Object.entries(small)){
  const q=+q0,s=new Set;
  for(const r of [0,1,3])for(let k=0;k<=q-r;k++){
    const l=q-r-k,t=k-l;
    if(t*t>4*q||(r===3&&k%2))continue;
    const val=pop(P^M)*k*l+pop(P^Z)*k*r+pop(M^Z)*l*r+2*(g(P)*k+g(M)*l+g(Z)*r);
    if(s.has(val))throw Error([q,r,k]);
    s.add(val);
  }
}
```
