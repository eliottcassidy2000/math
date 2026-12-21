# A length-12 presentation for the marked triangular clock

The [triangular finite-model parity law](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) holds at **every depth L≥12**, improving the [certified cutoff of 24](https://github.com/eliottcassidy2000/math/blob/284ca1ba6d6807f01cda01ecda96bfd06a05d0e8/research/littlewood-triangular-exact-order-explicit-depth-24.md). There is a four-relator presentation on the actual a,b marks; all relators have length at most 12. The key is to use three conjugates of the **mixed** translation, not separate translated factor bases.

Let a_j=b^j a b^(-j). Its translation is ((−1)^j,ζ^j) in Z⊕Z[ζ]. The first three such columns form an integral basis, of determinant 1. The common characteristic polynomial of the signed and cyclotomic registers is (X+1)(X²+X+1)=X³+2X²+2X+1. Use relators
```
 b^6,    [a_0,a_1],    [a_0,a_2],    a_0 a_1^2 a_2^2 a_3 .
```
Their freely reduced lengths are at most 6,8,12,12. The first three a-columns commute, since [a_1,a_2] is the conjugated first commutator. The recurrence puts a_3 in their generated subgroup; it also solves for a_0 in terms of a_1,a_2,a_3, so this subgroup is normalized in both directions by b. Every word now has form a_0^i a_1^j a_2^k b^q, 0≤q<6, and evaluation in the intended product is injective on these normal forms by the basis and the two phase registers. Thus this is an actual presentation, not just four sound tests.

For L≥12 every marked finite model is a quotient, and the two product factors split as before. The fixed pure triangular commutator [U,V] from the cutoff-24 note has length 12, so the rotation of order three still acts nontrivially. The universal pure witnesses and invisibility bounds give the same m,h search bands. For depth 12–23, retain **all** nonzero lattice multiples of length ≤L in the short-walk test, not just the six unit associates. If w is a multiplier, |w|≤2L/(√3 h), so its hex norm is ≤4L/(3h) and both coefficients are in the smaller-than-safe range [−ceil(2L/h),ceil(2L/h)]. The mixed dihedral magnitude is still m since 2m>L; six or more b letters cannot contribute a mixed relation because m+6>L. For d=0 the pure six-step cost depends only on the shortest vector h as before. These are exactly the same excursion formulas, now with the full multiplier list.

```js
function exactLow(L){
let best=Infinity,out=[];
for(let m=L-5;m<=L+1;m++)for(let h=L-6;h<=L+1;h++)for(let y=0;y<=h;y++){
 const order=6*m*(h*h-h*y+y*y);if(order>best)continue;
 let bad=2*Math.ceil(h/2)+6<=L;
 const D=Math.ceil(2*L/h);
 for(let A=-D;A<=D&&!bad;A++)for(let B=-D;B<=D&&!bad;B++){
 if(!A&&!B)continue;
 const x=A*h-B*y,z=A*y+B*(h-y);
 if(Math.max(Math.abs(x),Math.abs(z),Math.abs(x-z))>L)continue;
 for(const d of [0,m,-m]){
 if((z===0&&x===d&&Math.abs(d)<=L)||(x-z===d&&Math.abs(x)+Math.abs(z)+2<=L)){bad=true;break;}
 const v=d-x+z;
 if(Math.abs(x+v)+Math.abs(z+v)+Math.abs(v)+4<=L){bad=true;break;}
 }
 }
 if(bad)continue;
 if(order<best){best=order;out=[];}out.push([m,h,y,order]);
}
return out;
}

for(let L=12;L<24;L++){
 const got=exactLow(L), even=L%2===0, m=L-(even?5:3),h=L-(even?4:6);
 const y=(h-(even?2:3))/2,w=6*m*(h*h-h*y+y*y);
 if(got.length!==2||got.some(([M,H,Y,W])=>M!==m||H!==h||W!==w||
       !(Y===y||Y===h-y)))throw Error("depth "+L);
}
```

At L=12 the minimum is 2,058. This gives a uniform marked result from depth 12 onward, with no claim that depth 12 is minimal and no conclusion about halting in ordinary finite tables. The companion-matrix description is another instance of the two clocks becoming easier to control when one works in a shared basis rather than independently minimizing and then gluing their marks.
