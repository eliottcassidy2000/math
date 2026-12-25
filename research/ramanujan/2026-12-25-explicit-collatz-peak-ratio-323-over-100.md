# Sharpen the uniform numerical peak fence to 323/100

The [explicit 16/5 theorem](https://github.com/eliottcassidy2000/math/commit/0f4e1a55b618fb65c5d0cf0004e86bdc09c3041d) actually extends to **P/x>3.23 for every nontrivial shortcut Collatz cycle**. No newer transcendence conjecture or preprint is needed. This note gives only the changed constants; the proof of the cyclic word bound and the CF contradiction is unchanged. Inputs remain [Barina's 2^71 verification](https://link.springer.com/article/10.1007/s11227-025-07337-0) and [Simons–de Weger Lemma 12](https://math.deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf).

Set K=323/100. For the same J=ceil(10(e+4)/27), e=floor(log₂ x)≥71, the normalized overlap plus affine guard has length <0.1822: ln(323/300)/ln(3/2)<0.18219 and 5J/(9xL)<0.00001. This logarithmic comparison can be certified using the positive atanh series, with argument 23/623 for ln(323/300) and the usual log2/log3 bounds. Both 111 and 00 remain physically impossible. W/L<1.183 and d>2.7, so the previous word length and injectivity receipt is unchanged.

For the same q-grids 31,179,389 and their previous error bounds, the visit caps are now 6,34,71. Indeed floor(q(0.1822+2q*error))+1 gives these values. Consequently
```
A(e)=min(6 ceil((J+1)/31),34 ceil((J+1)/179),71 ceil((J+1)/389)).
U(e)=24(J+1)2^A(e)
```
bounds the shortcut cycle period. The fixed large-q estimate A(e)≤0.0676e+72 holds from J≤10(e+4)/27+1; 710/10503<0.0676. For e≥50000, log₂(12e)≤0.0004e (verified at the endpoint and by the derivative), so log₂ U(e)≤0.068e+72. Rhin would require x<2^9 U(e)^14.3/3, but
```
9+14.3(0.068e+72)=0.9724e+1038.6 < e     (e≥50000).
```
Thus those bins are excluded.

For all 49,929 smaller bins 71≤e<50000 we use an 8000-bit rational enclosure of ln3/ln2 to generate its shared CF prefix. The exact comparison U(e)(q_j+q_(j+1))≤2^(e+1) again contradicts the cycle identity. Independent integer replay in this turn returned zero failures, 2351 stable CF digits through a 3991-bit denominator, max queried U 3427 bits, and minimum 34-bit margin at e=78.

```javascript
function logbounds(base,B){let S=1n<<BigInt(B),p=BigInt(base),step=p*p,lo=0n;for(let i=0;i<=B;i++){lo+=(2n*S)/(BigInt(2*i+1)*p);p*=step}return [lo,lo+BigInt(B+3)]}
let [l2,h2]=logbounds(3,8000),[l3,h3]=logbounds(2,8000)
function cfden(n1,d1,n2,d2){let qs=[],q0=1n,q1=0n;while(d1&&d2){let a=n1/d1,b=n2/d2;if(a!==b)break;let q=a*q1+q0;qs.push(q);[q0,q1]=[q1,q];[n1,d1]=[d1,n1%d1];[n2,d2]=[d2,n2%d2]}return qs}
let qs=cfden(l3,h2,h3,l2);
function U(e){let J=Math.ceil(10*(e+4)/27),A=Math.min(...[[31,6],[179,34],[389,71]].map(([q,c])=>Math.ceil((J+1)/q)*c));return 24n*BigInt(J+1)*(1n<<BigInt(A))}
let fail=[],minmargin=500000,which=null,ptr=0;for(let e=71;e<50000;e++){let u=U(e);while(qs[ptr+1]<=u)ptr++;if(ptr+1>=qs.length){fail.push([e,'cf short']);break}let v=u*(qs[ptr]+qs[ptr+1]);let rhs=1n<<BigInt(e+1);if(v>rhs)fail.push([e,String(u)]);let margin=e+1-v.toString(2).length;if(margin<minmargin){minmargin=margin;which=e}}console.log({cfcount:qs.length,lastbits:qs.at(-1).toString(2).length,fail:fail.slice(0,20),numfail:fail.length,minmargin,which,U71:String(U(71)),U49999bits:U(49999).toString(2).length});
```
For a fully integral implementation of the small ceiling calculations, use floor((n+d−1)/d); n and d stay small exact integers in the replay. The rational CF and final comparison are BigInt throughout.

The limiting exponent barrier for this classical Rhin comparison alone is 3·3^(1/14.3), slightly above 3.239; the stronger 2018 primary form gives asymptotic 3.718589. Achieving a uniform cutoff closer to the latter requires an explicit, independently verified sharper all-height form or a finite-height bridge to the unknown 2018 H0. This new bound does not establish the existence or nonexistence of broader cycles.
