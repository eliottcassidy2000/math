# A rank-six pure Frobenius chart and its next ceiling

Continue the [rank-four extremizers](https://github.com/eliottcassidy2000/math/blob/344489f9c19b8210eef3f622ff2e39affa47af87/research/frobenius-rank-four-extremizers-two-supports-and-lifts.md) for V=F₂[t]/t^n, J=1+t. For every n≥6 the largest pure-switching support not contained in any higher-capacity rank-two or rank-four square-form support has size
    36·2^(n−6) = (9/16)·2^n.
There is a witness that uses valuation three, a direction level neither type of higher-capacity chart can contain.

On the first six coefficients write x=(a,b,c,d,e,f), and take the quadratic form
    q=ac+af+bc+bd+be+c+cd+d.
Its polar matrix is nonsingular: testing against coordinates 5,4,3,2,1,0, in that order, forces a,b,c,d,e,f all zero. It is J-invariant by substituting (a,b+a,c+b,d+c,e+d,f+e). Its exact q=1 lane sizes are (16,8,8,4,0,0) by the 64-address count below.

Use the upper triangular bilinear cocycle C whose diagonal is the linear part of q and whose entries above the diagonal are its cross terms. Lift J by adding the sign g=c(b+d). Its polarization equals C(Jx,Jy)+C(x,y), hence it defines an automorphism of the central extension. The four-step sign sum is b(1+a); hence the eight-step sum is zero because J^4 preserves a,b. Every active direction either runs a multiple of eight steps or has valuation at least two; in the latter case n≥6 and valuation≤3 mean its length is at least four, and when it is exactly four, b=0. No active orbit therefore returns with the wrong sign. As in the earlier charts, choose one sign per active orbit and use the skew sign of s(x)^(-1)s(y) for a section of the extension. Translations and J change the section only by switching signs. This lifts to every n≥6.

Any square form of larger capacity must have rank two or four, vanish on its radical, and have negative sign sum. The radical must then be t²V or t⁴V. In rank two its support cannot contain valuation three. For rank four, the classification shows that on the last basis vector of V/t⁴ the invariant form must vanish, so those supports likewise cannot contain valuation three. All remaining ranks have capacity at most 9·2^n/16 by the quadratic sign sum. Disconnected supports contain fewer than half of the directions. This proves the claimed next ceiling.

A small verification of the form and the sign sum:
```js
const J=x=>(x^(x<<1))&63, lanes=Array(6).fill(0);
for(let x=0;x<64;x++){
 const v=i=>x>>i&1, a=v(0), b=v(1), c=v(2), d=v(3), e=v(4), f=v(5);
 const q=a*c^a*f^b*c^b*d^b*e^c^c*d^d;
 if(q)lanes[Math.log2(x&-x)]++;
 let y=x,s=0;
 for(let i=0;i<4;i++){s^=(y>>2&1)*((y>>1^y>>3)&1);y=J(y);}
 if(s!==b*(1^a))throw Error("four-return");
}
if(String(lanes)!=="16,8,8,4,0,0")throw Error("lanes");
```
