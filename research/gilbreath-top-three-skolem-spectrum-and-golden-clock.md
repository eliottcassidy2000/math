# Reflected Gilbreath endpoint spectra and the golden clock

The [complete top-three automaton](https://github.com/eliottcassidy2000/math/blob/f005e04f05f16c71e079ee382e3eb4f263f72f05/research/gilbreath-top-three-reset-rails-periodic-and-composite.md) has ten possible recurrent cycles. Here is their exact exponential spectrum. This extends the [top-two spectral formula](https://github.com/eliottcassidy2000/math/blob/216d094b9220666ef9114941d762167e2e08cc40/research/gilbreath-periodic-reset-exact-skolem-spectrum-and-period.md) to the reflected third control, S−3.

## Shifted modes, including the reflection

Begin in the periodic part after the finite transients, at edge length m. If e_h=−1 follows z_h zero controls, the reflected-prefix update adds 2 at every position j=0,…,z_h; otherwise that correction is zero. Denote the correction at (j,h) by f_(j,h). Write E and F_j for the Fourier amplitudes of e_h and f_(j,h) at the control root of unity λ, using e_h=sum E_λ λ^h. A phase rotation multiplies all these amplitudes by the same root-of-unity factor.

Set μ=1+λ. For μ nonzero, the exact coefficient of μ^n in the endpoint sequence is
```
  2(μ/λ)^m [ E_λ + μ^(-1) sum_j F_(j,λ) (λ/μ)^j ].
```
In the endpoint generating function, the direct E(z) term cancels the ordinary control forcing outside the Pascal transform. The remaining control terms use w=z/(1−z). For a Fourier mode, λw/(1−λw)=λz/(1−μz). Evaluating the numerator at z=1/μ gives the formula. The μ=0 term has no nonzero exponential base. The separate pole at z=1 gives the polynomial part, which can depend on the seed.

| Cycles, up to rotation | Nonzero exponential bases in characteristic zero |
|:--|:--|
| 0, − | none |
| +, +0, +−, −0, 0−−−, +−00 | 2 only |
| 0−− | 2 and both roots of X²−X+1 |
| 00−−− | 2 and all four roots of X⁴−3X³+4X²−2X+1 |

Both period-four schedules lose all their nonconstant primitive modes. That cannot be explained by the disappearance of λ=−1 alone; it is a cancellation with the reflection term.

## The golden period-five clock

For 00−−− and primitive ζ of order five, the cleared Fourier bracket reduces to −2−ζ²−ζ³ modulo Φ₅ (the replay computes this over the integers). Put u=ζ²+ζ³. Then u²+u−1=0, so u is not −2 in any characteristic: the polynomial has value 1 at −2. Accordingly all four nonconstant shifted modes survive modulo every odd p≠5; the additive and base-2 terms are separate.

Since 1+ζ=ζ^(-2)u, the inverse choice ζ^(-1) keeps u unchanged and gives a ratio of order five between the two shifted bases. The other two primitive choices replace u by its conjugate u'=−1/u. The joint modular period of all four nonconstant modes is therefore exactly
```
 lcm(5, ord(u), ord(u')) = lcm(10, ord(u)).
```
Indeed any common period must kill the ratio of order five; then it must kill both quadratic units. Conversely those three conditions suffice. At split primes the period divides lcm(10,p−1); at nonsplit primes u^(p+1)=−1 and it divides lcm(10,2(p+1)). This is an actual golden-ratio unit, not just an equal count. The analogy with [the archived signed norm-one sections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md) is the correlated conjugate clocks; here the norm is **minus** one.

These results describe prescribed periodic schedules. They do not certify the actual prime-2 wall.

## Exact replay

The code multiplies the Fourier bracket by μ^(J+1), with J the maximal correction address, omits the harmless common Fourier normalization, and reduces the resulting integer polynomial modulo Φ_d for each candidate order d.

```js

const W=['+','0','-','+0','+-','-0','0--','0---','+-00','00---'];
const phi={1:[-1,1],2:[1,1],3:[1,1,1],4:[1,0,1],5:[1,1,1,1,1]};
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)+(b[i]??0));
const mul=(a,b)=>{const z=new Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;};
const pow=(a,n)=>{let p=[1];for(let i=0;i<n;i++)p=mul(p,a);return p;};
const mon=(a,n)=>Array(n).fill(0).concat(a);
const rem=(x,y)=>{let z=x.slice();for(let i=z.length-1;i>=y.length-1;i--){let v=z[i];for(let j=0;j<y.length;j++)z[i-y.length+1+j]-=v*y[j];}return z.slice(0,y.length-1);};
function spectrum(w){const P=w.length;
 const Z=Array.from(w,(c,i)=>{if(c!=='-')return -1;let j=0;while(w[(i-j-1+P)%P]==='0')j++;return j;});
 const J=Math.max(0,...Z),E=Array.from(w,c=>c==='+'?1:c==='-'?-1:0),L=[];
 for(let d=1;d<=P;d++)if(P%d===0&&d!==2){let A=[0];for(let i=0;i<P;i++){
  let B=pow([1,1],J+1).map(v=>v*E[i]);
  for(let j=0;j<=Z[i];j++)B=add(B,mon(pow([1,1],J-j).map(v=>2*v),j));
  A=add(A,mon(B,((-(i+1)%d)+d)%d));
 }const R=rem(A,phi[d]);if(R.some(x=>x!==0))L.push([d,R]);}
 return [w,L];}

console.log(JSON.stringify(W.map(spectrum)));
```
