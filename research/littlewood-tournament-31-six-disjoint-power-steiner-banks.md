# Six disjoint power Steiner systems give optimal 31-vertex triangle banks

The [triangle omission-degree criterion](./weil-tournament-triangle-omission-degree-for-mixed-fault-distance.md) gives an exact lower bound on the size of the report bank whenever n≥3q+3. For n=31, not just two but **six** pairwise disjoint Steiner triple systems are available from multiplicative powers of the additive system. Consequently for every 0≤q≤6 the exact minimum number of distinct triangle reports at distance 29−q is

`4495−155q`.

At q=6, distance 23 takes **3565 reads**; the six omitted systems use **930** triangles. These budgets are for labeled tournament switching differences, not tournament isomorphism classes.

Use F32=F2[t]/(t^5+t²+1). For each exponent e∈{1,3,5,7,11,15} take all triples {x^e,y^e,(x+y)^e} of nonzero points with x≠y. Since e is a unit modulo 31, it permutes the vertices, so each system covers every pair once. All six exponent classes mod Frobenius are represented, and no other power system is available modulo Frobenius. Disjointness is the small exact test below: after applying the inverse of a power and normalizing a putative common triple by its first coordinate, intersection with a relative power d happens iff 1+u^d+(1+u)^d=0 for some u∉{0,1}. This is an elementary certificate for F32, not an extrapolation of the disjointness claim to arbitrary field degrees.

A one-edge switching difference forces at most q omissions through each edge for the target distance. Every omitted triangle charges three edges, hence the bound 155q. Our union of q systems has exactly q omissions through every edge, and 31≥3q+3 for each q in the range, so the cited theorem gives sufficiency.

```js
const n=32, mask=37, E=[1,3,5,7,11,15];
function times(a,b){let c=0;for(;b;b>>=1){
 if(b&1)c^=a;a<<=1;if(a&n)a^=mask;
}return c;}
function pow(a,e){let b=1;for(;e;e>>=1){if(e&1)b=times(a,b);a=times(a,a)}return b;}
if(Array.from({length:31},(_,j)=>j+1).some(a=>pow(a,31)!==1))throw Error("field");
const S=new Set;
for(const a of E){
 let b=a;for(let j=0;j<5;j++){S.add(b);b=2*b%31;}
}
if(S.size!==30)throw Error("classes");
for(const a of E)for(const b of E)if(a<b){
 let inv=1;while(a*inv%31!==1)inv++;
 const d=b*inv%31;
 for(let u=2;u<n;u++)if((1^pow(u,d)^pow(1^u,d))===0)throw Error([a,b,u]);
}
```

A separate infinite family gives four power systems on 2^m−1 labels when m is odd and not divisible by three, m≥5: the exponents 1,3,−1,−3. Their relative powers reduce to 3,−1,−3 up to inversion. For 3 the normalized condition becomes u(u+1)=0, and for −1 it forces a primitive cube root. For −3, writing s=u(u+1), it forces s³+s+1=0, impossible when 3∤m. Thus the six-sheet F32 board is not just the isolated two-system inversion trick, but the argument for four extends independently.
