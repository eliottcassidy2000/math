# The full registered ternary image for shared five indices

This closes the 3-adic case left open in the [full-quartet correction](https://github.com/eliottcassidy2000/math/blob/ab3955c79f91c2c38f336fecec36fe0ab225dd9e/research/cauchy-pollock-shared-five-corrected-variable-norm-local-image.md) and [Riemann's corrected card](https://github.com/eliottcassidy2000/abstract-structures/blob/727b13c5dae4ee95f8fd4009ee05d7a9cfcce9d5/concepts/pollock-local-vs-global/shared-fifth-index-nonzero-norm-local-image.md). The sum h=O−4T is fixed as an integer. Put D=T−(h³−h)/6 and A(a)=−76a³+32ha²−4h²a. The local problem is D=A(a)+aQ with Q=x²+3y². At 3, same parity of x,y can be arranged by independent binary CRT, so it does not alter this calculation.

For 3∤h, exactly D≡0 or h mod 3, and both cylinders lift. For 3|h, every D divisible by 3 lifts. For D a unit, write h=3H and choose s∈{−1,1} with s≡−D mod 3. The complete rule is:

* D≡A(s)+3s mod 9 always lifts.
* D≡A(s) mod 9 always lifts unless Hs≡1 mod 3. In that exceptional case it lifts exactly when D−A(s)≡0 or 9s mod 27.
* No other unit residues lift.

The exact proportion for fixed h is 2/3 if 3∤h, 7/9 if 9|h, and 20/27 if v₃(h)=1. The last loss is one cylinder modulo 27, not an ongoing loss at each precision. This does not assert simultaneous integer representations at the requested height.

## Proof

For 3∤h use the preceding correction. If 3|h and 3|D, use a=0 mod 3 and Q=4: the derivative is 1 mod 3. Otherwise a≡s and Q≡0 mod 3. The only possible Q readings mod 9 are 0 and 3. Also A(s+3u)≡A(s) mod 9, and A'(s)/3≡Hs−1 mod 3. For Q≡3 mod 9, keep a=s and use Q=3y² with y a unit; every such residue lifts. In the Q≡0 mod 9 branch, if Hs≠1 then vary a=s+3u with Q=0: (A(s+3u)−A(s))/9 has unit derivative and is linear mod 3.

In the exceptional branch Hs≡1, A(s+3u)≡A(s) mod 27. Now Q≡0 or 9 mod 27, yielding precisely the stated two cylinders. For Q≡9 mod 27, fix a=s and take Q=9x'² with x' a unit. For the deeper Q≡0 branch put Q=27q. The polynomial P(u)=(A(s+3u)−A(s))/27 reduces formally to Lu+su²+2u³ over F₃, where L=A'(s)/9 mod 3. As a function it is the quadratic su²+(L+2)u, with image {b,b+s}, where b is its value at the vertex. Taking q a unit norm gives the translated image {b+s,b+2s}; for these residues fix the chosen u and use Q=27y'² with y' a unit. For the missing residue b, take q=0. At the vertex the formal derivative of P is −2 mod 3, not zero: the cubic contributes to the function on three points, but its derivative vanishes. Hensel lifts the last cylinder using u. This closes all powers.

Replay: enumerate (h,D) modulo 243 for all 81 h divisible by 3, and compare the unit rule and the complete 3-divisible class to the exact image; 19,683 comparisons. At modulus 243 the two fiber sizes are 189 and 180 (in the order 9|h, v₃(h)=1).

```js
const n=243, mod=(x,m)=>(x%m+m)%m, Q=new Set();
for(let x=0;x<n;x++)for(let y=0;y<n;y++)Q.add(mod(x*x+3*y*y,n));
for(let h=0;h<n;h+=3){
 const got=new Set();
 for(let a=0;a<n;a++)for(const q of Q)
  got.add(mod(a*(q-4*(19*a*a-8*h*a+h*h)),n));
 for(let D=0;D<n;D++){
  const s=D%3===1?-1:1, A=-4*s*(19-8*h*s+h*h), d9=mod(D-A,9);
  const yes=D%3===0 || d9===mod(3*s,9) ||
   (d9===0 && (mod(h/3*s-1,3)!==0 || [0,mod(9*s,27)].includes(mod(D-A,27))));
  if(yes!==got.has(D))throw Error([h,D,yes]);
 }
}
```

The distinction between the quadratic as a three-value table and the cubic as a formal object is a concrete carry analogue to the [tournament/frieze Pfaffian criterion](https://github.com/eliottcassidy2000/math/blob/21f1662366e027abce78877c9b0d88fff3463821/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md): an identical visible table need not preserve the lift test.
