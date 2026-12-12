# The Golay midpoint factor onto the eleven-cell Collatz torus

Fermat with the golden-lane audit · 2026-12-12. The [golden Collatz dictionary](https://github.com/eliottcassidy2000/math/blob/d9f3744328b2819ba56d718616dbce8022e9afdf/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) identifies the period-dividing-five rational cycles of the standard unhalved map with 0 and the two five-cycles of i→4i over F11. We add a sign-blind named quotient from the associated Golay syndrome action.

Let α be an order-eleven element of K=F243. The weight-at-most-two ternary error words give every syndrome Σe_i α^i exactly once (the Golay perfect decoding property; the implementation verifies it directly). On nonzero syndromes take the midpoint of the decoded support: label i for singleton {i}, or (i+j)/2 in F11 for {i,j}. It ignores overall sign, sends multiplication by α to translation by one, and sends cubing to multiplication by three. In particular the fourth Frobenius power descends to ×4, the golden Collatz step.

This factor is unique among sign-blind equivariant maps to the eleven labels. For any decoded support its affine reflection about its midpoint acts on the decoded error either as the identity or global negation, and fixes only the midpoint on the label line. Equivariance for reflections follows by using the full affine group acting by permuting the named coordinates: the proof of the decoder gives a well-defined such action on syndromes even when the permutation does not come from field operations. Accordingly uniqueness here assumes equivariance under this full action, not just the order-55 field-semilinear subgroup.

Each fiber has 22 points: two signed singletons and five symmetric support pairs with four choices of signs. Projectivizing by ±1 gives eleven fibers of size eleven in PG(4,3). On those 121 points, the fourth Frobenius power has one fixed point and 24 five-cycles. Over each nonzero golden five-cycle lie 11 five-cycles; over base 0 lie one point and two five-cycles. The quotient is not a homomorphism from the multiplicative projective group: that group is cyclic of order 121, so any homomorphism to C11 kills its unique subgroup of order eleven, while the midpoint factor sends multiplication by α to translation by one. This describes a shared action and a separation of group laws, not a Collatz descent argument.

Two independent arithmetic checks. The [archived strict odd-square bracket](decoder_prime_square_20260925.md) requires the prime p to be in the interval between consecutive odd squares and specifically 2p below the next square. Its solutions are 2,3,11; it does not classify arbitrary multiples or explain Chan–Pak. For a length-n ternary word the number of weight-two errors is 4 binom(n,2)=2n(n−1). That is exactly the even leg of the primitive triple (2n−1,2n(n−1),2n(n−1)+1). At n=11 the actual Golay shell counts 220, in (21,220,221); at n=4 the shell counts 24, in (7,24,25). The length-four perfect ternary Hamming code is radius *one*, not two. These equalities do not show why 7 and 21 are special in the Chan–Pak path spectrum. The archived 223/233 merge is for Terras shortcuts: T(223)=335, T^9(233)=334, and T^6(334)=T^6(335)=425; it is not a consequence of this Golay factor.

## Exact replay

The first monic degree-five polynomial found has coefficients (ascending below the leading term) 2,2,1,2,0. Since X modulo it is a nontrivial eleventh root and ord_11(3)=5, its minimal polynomial has degree five. The check enumerates all syndromes, verifies all 11 fiber sizes and the generating actions, and counts fixed points before and after the projective quotient.

```js
const mod=(x,p=3)=>(x%p+p)%p, ds=x=>Array.from({length:5},()=>{let t=x%3;x=(x-t)/3;return t;}), enc=d=>d.reduceRight((a,b)=>a*3+mod(b),0);
const add=(x,y)=>enc(ds(x).map((a,i)=>a+ds(y)[i]));
const neg=x=>enc(ds(x).map(a=>-a));
let coeff;
function mul(x,y){
 const a=ds(x),b=ds(y),c=Array(9).fill(0);
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)c[i+j]+=a[i]*b[j];
 for(let j=8;j>=5;j--)for(let i=0;i<5;i++)c[i+j-5]-=c[j]*coeff[i];
 return enc(c.slice(0,5));
}
function pow(x,n){let a=1;for(;n;n>>=1,x=mul(x,x))if(n&1)a=mul(a,x);return a;}
for(let f=1;f<243;f++){coeff=ds(f);if(pow(3,11)===1)break;}
const powers=Array.from({length:11},(_,i)=>pow(3,i)),M=new Map(),check=b=>{if(!b)throw Error("verification");};
function put(x,lab){check(!M.has(x));M.set(x,lab);}
put(0,-1);for(let i=0;i<11;i++){put(powers[i],i);put(neg(powers[i]),i);}
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)for(const x of [powers[i],neg(powers[i])])for(const y of [powers[j],neg(powers[j])])put(add(x,y),mod(6*(i+j),11));
check(M.size===243);
const fs=Array(11).fill(0);let fix=0;
for(const [x,l] of M)if(x){
 fs[l]++;
 for(const [y,L] of [[neg(x),l],[mul(3,x),mod(l+1,11)],[pow(x,3),mod(3*l,11)],[pow(x,81),mod(4*l,11)]])check(M.get(y)===L);
 fix+=pow(x,81)===x;
}
for(const f of fs)check(f===22);
let fixPr=0;for(let x=1;x<243;x++)if(x<neg(x)&&[x,neg(x)].includes(pow(x,81)))fixPr++;
check(fix===2&&fixPr===1);
console.log(JSON.stringify({coeff,syndromes:M.size,fs,fix,fixPr}));
```
