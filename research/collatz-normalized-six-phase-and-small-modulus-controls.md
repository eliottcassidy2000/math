# Normalize the length-27 Pell veto before lowering the modulus

This answers the small-modulus question for the [20-odd second-cooling length-27 near miss](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md) and tests transfer to two older reciprocal square-mark problems. No general Collatz descent is asserted.

**The smallest common normalized residue modulus for the two weakened divisibility marks is six.** On both actual reduced rays, X is always a multiple of 4. Divide out this forced content: set t=X/4. Multiplication by the norm-one unit has matrix
`[[3,1],[2,3]] mod 6`
on (t,Y). Indeed the coefficients before reduction are U, KV/4, 4V, U, where K=6981957410 and (U,V)≡(3,2) mod 24. In particular KV/4 is integral, the sublattice is preserved, and the reduction uses exactly six residues in each coordinate. The two starts reduce to (1,3) and (0,5); the common cycle is
`(1,3) → (0,5) → (5,3) → (0,1) → (1,3)`.
Negating Y and overall sign give no additional states. The two required tests are now t even and Y divisible by 3. Each passes on half the cycle, in complementary phases. Thus there is even a two-state quotient via the two Boolean marks.

The minimality is in the **common-modulus projection of the weakened target**: projecting {t even, 3|Y} to mod m retains the parity constraint iff 2 divides m, and retains the ternary constraint iff 3 divides m. Any m<6 hides at least one; the surviving mark alone accepts a state of this same orbit. This does not claim minimality for a different choice of coordinates or for testing the original higher divisibilities by a different theorem. The unmarked norm's prior local control projects to (4,3), which passes both marks and lies outside the four-state orbit.

## Two hostile controls for transfer

The [square-drop and raw-chord rays](https://github.com/eliottcassidy2000/math/blob/d3ab650d783e7780764f91e317a18b3f47f42149/research/collatz-square-drop-rays-ordinary-rival-sum-veto-mod61.md) cannot add square seed-plus-ordinary-rival, but their marked exponents h=6 and h=1 respectively pass **every square-residue modulus up to 24 simultaneously** for that extra square. On the [reciprocal square-drop/rival-sum rays](https://github.com/eliottcassidy2000/math/blob/1237d90748f2fe01099ce0d64a4ed156737fc8e5/research/collatz-square-drop-rival-sum-exact-two-rays-reverse-phase-veto.md), the analogous h=1 and h=16 pass every such modulus for the omitted raw chord. The exponent h counts sixth powers of the respective fundamental unit from the published marked starts. The same exponent works throughout the bank for each ray, so no Boolean combination of these small necessary square tests can exclude the extra mark on the full ray. This is a checked nontransfer for those two examples, not a claim about all other words or all small modular observations. In contrast, the [length-31 third-square screen](https://github.com/eliottcassidy2000/math/blob/b7527a2afbaa951a453cc53adc197dae908b094c/research/collatz-step-five-third-square-excluded-through-32.md) has a mod-5 veto on two of its ten rays, but that is a frozen nonsquare, not an opposite-phase test.

```js
const md=(x,m)=>(x%m+m)%m;
function unitPow(e,k,D){
 let a=1n,b=0n;
 for(let i=0;i<k;i++)[a,b]=[e[0]*a+D*e[1]*b,e[1]*a+e[0]*b];
 return [a,b];
}
function coeff(z,D,e,h,M){
 for(let i=0;i<h;i++)z=[md(e[0]*z[0]+D*e[1]*z[1],M),md(e[1]*z[0]+e[0]*z[1],M)];return z;
}
const U=unitPow([579n,34n],6,290n),V=unitPow([530n,69n],6,59n);
const S=[[98080023079498n,5759457268275n],[4634258n,272133n]];
const T=[[7686054n,1000639n],[1061200108674n,138156486481n]];
function value(kind,s,h,p){
 const P=BigInt(p);
 if(kind===0){
  const [X]=coeff(s,290n,U,h,58n*81n*P);if(X%58n)throw Error();
  const d=X/58n,n=4n*(59n*d*d-23n);if(n%81n)throw Error();
  return md(n/81n,P);
 }
 const [,d]=coeff(s,59n,V,h,81n*P);const n=290n*d*d-65n;if(n%81n)throw Error();return md(n/81n,P);
}
function safe(k,s,h,m){
 for(let p=2;p<=m;p++){const v=value(k,s,h,p),P=BigInt(p);
 if(!Array.from({length:p},(_,x)=>BigInt(x*x)%P).includes(v))return false;}
 return true;
}

const states=[[1,3],[0,5],[5,3],[0,1]];
const map=([t,y])=>[(3*t+y)%6,(2*t+3*y)%6];
for(let i=0;i<4;i++){
 const [t,y]=states[i];
 if(String(map(states[i]))!==String(states[(i+1)%4]))throw Error("orbit");
 if((t%2===0)===(y%3===0))throw Error("flags");
}
for(let m=1;m<6;m++){
 const survives=states.some(([t,y])=>(m%2!==0||t%2===0)&&(m%3!==0||y%3===0));
 if(!survives)throw Error("smaller projection");
}
for(const [k,arr,j] of [[0,S,[6,1]],[1,T,[1,16]]])
 for(let i=0;i<2;i++)if(!safe(k,arr[i],j[i],24))throw Error("small-modulus control");
```
