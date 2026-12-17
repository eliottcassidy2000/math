# Two slipped sheet names need 9, 9, or 13 checksum bits

Extend the [trusted calibration syndrome for one slip](https://github.com/eliottcassidy2000/math/blob/bcb45c2b897d70b607d4a28d649a9d21e9db736c/research/gilbreath-period37-calibration-syndrome-frobenius-bit-price.md). A trusted binary linear checksum on the global-reversal quotient can identify any **zero, one or two** slipped vertices with exactly:

| Covariance required | Fewest bits |
|---|---:|
| None | 9 |
| Frobenius squared | 9 |
| Frobenius | 13 |

Thus the square action costs no bits for two slips, unlike the one-slip case. This concerns checking the calibration register itself; it gives no claim about recovering from corrupt checksum bits, reading a quadrilateral, or proving Gilbreath.

A valid checksum has different syndromes on the 172 error patterns with weight at most two. Equivalently its binary kernel contains no nonzero word of weight at most four. The all-ones word must be in the kernel to respect global reversal.

## Unconstrained and full transport

Include zero with the 18 column labels, making a 19-element binary Sidon set: all sums of unordered distinct pairs are different. No such set fits in eight bits, since dimension eight has exact maximum 18 in the [Czerwinski–Pott table](https://www.aimsciences.org/article/doi/10.3934/amc.2023054). Nine bits work with the following column labels (ordinary binary integer encoding):

    317,415,323,265,412,303,226,137,258,284,369,383,39,485,55,172,298,83.

Their XOR is zero and the 171 pair sums after adjoining zero are distinct and nonzero.

For full Frobenius use the cyclic order of the 18 vertices and identify the checksum with reduction of a polynomial mod a divisor μ of the all-ones polynomial

    (X¹⁸−1)/(X−1) = (X+1) (X²+X+1)² (X⁶+X³+1)².

Indeed an invariant binary kernel is an ideal in the cyclic shift module, and every such divisor yields a candidate quotient with dimension deg μ. Exact division on the 172 error polynomials over all 18 divisors gives a unique minimum degree, 13, with μ=(X+1)(X⁶+X³+1)².

## Frobenius square

Separate even and odd positions in Frobenius order into two polynomials of length nine. The square action shifts each cyclically. The module for these two rows decomposes into two copies each of F₂, F₄ and F₆₄, with irreducible moduli 3,7,73 in binary encoding. On each residue-field two-vector (A,B), the local quotient is zero, the two-dimensional identity, or a one-dimensional linear form B or A+kB. These list all kernels: an invariant binary kernel splits into the primary parts and is a vector subspace over each generated residue field. At the F₂ part only zero or A+B is permitted, since the all-ones word has local value (1,1) there and zero at the other two factors.

One 9-bit example sends (A,B) to A+B at modulus 3, to A at modulus 7, and to A+(X+1)B at modulus 73. The columns are equivariant by multiplication by the residue of X in each component. The 172 outputs are distinct, and the unrestricted Sidon bound also applies, so nine is sharp. The finite decomposition scan gives exactly 54 kernels of this minimum dimension.

### Replay

```js
function rem(a,b){
  const db=31-Math.clz32(b);
  while(a!==0 && 31-Math.clz32(a)>=db) a^=b<<(31-Math.clz32(a)-db);
  return a;
}
function raw(a,b){let s=0;while(b){if(b&1)s^=a;a<<=1;b>>=1;}return s;}
const ok=S=>new Set(S).size===172;
const E=[0];for(let i=0;i<18;i++){
  E.push(1<<i);for(let j=0;j<i;j++)E.push(1<<i|1<<j);
}
const v=[317,415,323,265,412,303,226,137,258,284,369,383,39,485,55,172,298,83];
if(v.reduce((s,i)=>s^i,0)||!ok(E.map(e=>v.reduce((z,w,i)=>z^(e>>i&1?w:0),0))))throw Error("bare");
let min=99,full=[];
for(let a=0;a<2;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
  let f=1;for(const [p,k] of [[3,a],[7,b],[73,c]])for(let j=0;j<k;j++)f=raw(f,p);
  let d=31-Math.clz32(f);
  if(d<=min&&ok(E.map(x=>rem(x,f)))){if(d<min){min=d;full=[];}full.push(f);}
}
if(min!==13||full.join()!=="12483")throw Error("full");
const F=[3,7,73],D=[1,2,6];
const M=F.map((f,j)=>{
  const d=D[j],keys=j?[-3,-2,-1,...Array.from({length:1<<d},(_,k)=>k)]:[-3,1];
  return keys.map(k=>({k,d:k===-3?0:k===-2?2*d:d,s:E.map(x=>{
    let a=0,b=0;for(let i=0;i<9;i++){a|=(x>>(2*i)&1)<<i;b|=(x>>(2*i+1)&1)<<i;}
    a=rem(a,f);b=rem(b,f);
    return k===-3?0:k===-2?a|(b<<d):k===-1?b:a^rem(raw(k,b),f);
  })}));
});
min=99;let count=0,example=false;
for(const a of M[0])for(const b of M[1])for(const c of M[2]){
  const d=a.d+b.d+c.d;
  if(d<=min&&ok(a.s.map((x,i)=>x|(b.s[i]<<a.d)|(c.s[i]<<(a.d+b.d))))){
    if(d<min){min=d;count=0;}count++;
    if(a.k===1&&b.k===0&&c.k===3)example=true;
  }
}
if(min!==9||count!==54||!example)throw Error("square");
```
