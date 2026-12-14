# Exponential precision is necessary for exact Frobenius seed recognition

The [finite recognition theorem](https://github.com/eliottcassidy2000/math/blob/019c0729e008e19d393e2a4ff4b413f093edd5d6/research/rule90_general_prime_clock_frobenius_finite_recognition_20261214.md) says that on width D=p^h, reduction modulo p^(2D) detects whether a stencil lifts exactly to σ(U)=U^p with σ(J)=J^p. It needs only h+2 digits if the augmentation is a unit. The zero-augmentation branch really can require exponentially many digits in h:

* For every prime p and h≥1, a nonexact seed passes at least D−h digits.
* For p=2 and h≥3 there is a four-tap nonexact seed that passes 3D/2−h digits.
* On the eight-clock, the four-tap seed 1+J²+J⁴+J⁶ passes **11 digits** (modulus 2048) yet has no exact lift. The first universally decisive precision on that clock is exactly 12, by the finite exhaustion below.

These are bounds for *recognition of the seed*, not an obstruction to a particular higher-digit representative alone.

## Piecewise character values and the loss at the augmentation

Work over Q_p[C_D] initially and let

    E_k = p^{−(h−k)} Σ_{j=0}^{p^{h−k}−1} J^{p^k j}.
    e_0=E_0,     e_k=E_k−E_(k−1) (1≤k≤h).

Then E_k projects onto characters of order at most p^k, and e_k retains precisely the order-p^k shell. This follows by summing a geometric progression at a root of unity, including evaluation 1 for the trivial character. The denominator of e_k divides p^(h−k+1) for k≥1; that of e_0 is p^h.

For every prime take constant character value x_k=p^(p^(h−k)) on shell k. Put U=Σ e_k x_k. On k≥1, σ(U) has value x_(k−1)=x_k^p. At k=0 its value is x_0, not x_0^p, so the full error is (x_0−x_0^p)e_0. Its coefficients have exact valuation D−h. The element U itself is integral: the top summand p e_h is integral and every lower summand is divisible by p, since p^j≥j+2 for j≥1 except (p,j)=(2,1). At that exceptional binary shell, its coefficient can also contribute modulo 2. More precisely, for p≥3 (or h=1 with any p), the seed is

    p e_h ≡ −Σ_{j=0}^{p−1} J^{p^{h−1}j} (mod p).

For p=2 and h=1 the seed is 1+J; for p=2 and h≥2, the next shell also survives and the seed is the sum of the two shell residues (the symmetric difference of the two corresponding subgroup masks), equivalently 1+J^(D/2)+Σ_{j=0}^3 J^(jD/4) = J^(D/4)+J^(3D/4) in F₂[C_D]. In these cases the seed is nonzero with zero augmentation, so it is not on the [exact list](https://github.com/eliottcassidy2000/math/blob/054680365a35ddaaadf1acea3c041bad1b452d02/research/hardy_rule90_all_exact_binary_frobenius_clock_stencils_20261214.md) (at arbitrary p, use the finite recognition theorem's exact list).

## Binary quarter-turn improvement

For h≥3 put a=D/8. At a primitive D-th root ζ, choose top value 2(ζ^a+ζ^(−a)). Its square is 8 regardless of which primitive character is used: ζ^(2a) and ζ^(−2a) are opposite fourth roots. Define

    U = 2 e_h (J^a+J^(−a)) + Σ_{k=0}^{h−1} e_k · 2^(3·2^(h−k−1)).

At every nontrivial character its square agrees with the value of U at the squared character. At the trivial character the defect is 2^(3D/2)−2^(3D), and therefore the error in the integral clock has *exact* valuation 3D/2−h. The lower-shell terms vanish modulo 2: at k=h−1 valuation is already 3−2=1, and going down the exponent doubles while denominator cost grows by at most one. The top term is integral because 2e_h=1−J^(D/2). Its reduction has four positions ±a and D/2±a, so is nonzero of even augmentation. It cannot have an exact lift. Multiplication by a monomial shifts the seed without changing the residual precision.

This is a reverse use of the [ramified tournament recurrence](https://github.com/eliottcassidy2000/math/blob/5b210080cb0ae1d466639cc54b71a2c7faa6cbe4/05-knowledge/results/session111_scale_connections_20261030/README.md): first make the ramified shells agree exactly along the squaring chain, then return the remaining augmentation error to the unsplit lattice. The lost h digits are the denominator of a single rational projector, not a failure of linear Pascal evolution. This neither realizes a tournament Hamilton path count nor constructs global shtuka descent.

## Integer replay

The finite witness at h=3 has coefficients

    [17,74,1,198,1311,330,1711,454].

It reduces to the indicated four-tap seed. Its residual has coefficients divisible by 2048 and at least one not divisible by 4096 (without changing this representative). A stronger alternative representative at modulus 4096 is not ruled out by that fact. This replay checks that witness and the whole quarter-turn construction at four larger widths as well:

```js
function check(a,p,r) {
 const n=a.length;
 function mul(u,v) {
  let w=Array(n).fill(0n);
  for(let i=0;i<n;i++) for(let j=0;j<n;j++)
   w[(i+j)%n]+=u[i]*v[j];
  return w;
 }
 let v=Array(n).fill(0n);v[0]=1n;
 for(let j=0;j<p;j++)v=mul(v,a);
 for(let j=0;j<n;j++)v[(p*j)%n]-=a[j];
 const q=1n<<BigInt(r);
 if(v.some(x=>x%q)||v.every(x=>x%(2n*q)===0n))throw Error('precision');
}
check([17,74,1,198,1311,330,1711,454].map(BigInt),2,11);
for(let h=3;h<=7;h++){
 const D=2**h,b=D/8,U=Array(D).fill(0n);
 U[b]++;U[D-b]++;U[D/2+b]--;U[D/2-b]--;
 function addE(k,x){
  const q=2**(h-k);
  if(x%BigInt(q))throw Error('nonintegral');
  for(let j=0;j<q;j++)U[j*(2**k)]+=x/BigInt(q);
 }
 for(let k=0;k<h;k++){
  const x=1n<<BigInt(3*2**(h-k-1));
  addE(k,x);if(k)addE(k-1,-x);
 }
 if(U.filter(x=>x%2n).length!==4)throw Error('seed');
 check(U,2,3*D/2-h);
}
```

## Exact 12-digit stop on the eight-clock

The eight-clock has only nine exact seeds: zero and the eight single shifts. At precision 8 (modulus 256), the only further seeds are bit masks 85 and 170, and they are shifts of each other. At precision 12 (modulus 4096) neither remains. This exhausts seed ambiguity, not just the particular 11-digit representative.

The search expands a valid row a at precision r by adding 2^r b for a binary digit row b. Modulo 2^(r+1), the square is unchanged by that operation, while σ adds 2^r times the doubling image of b. Odd residual addresses must therefore vanish at the next precision, and each even address fixes just the XOR of its two preimage bits. The following exhaustion tries every compatible choice with neither sampling nor a cap on the number of states.

```js
function suitable(mask,stop){
 const n=8;
 function recur(a,r){
  if(r===stop)return true;
  const s=1<<r,v=new Int32Array(n);
  for(let i=0;i<n;i++){
   v[(2*i)%n]+=a[i];
   for(let j=0;j<n;j++)v[(i+j)%n]-=a[i]*a[j];
  }
  for(let k=1;k<n;k+=2)if(v[k]%(2*s))return false;
  for(let x=0;x<16;x++){
   const b=a.slice();
   for(let i=0;i<4;i++){
    const bit=x>>i&1;
    b[i]+=s*bit;b[i+4]+=s*(bit^(v[2*i]/s&1));
   }
   if(recur(b,r+1))return true;
  }
  return false;
 }
 return recur(Array.from({length:n},(_,i)=>mask>>i&1),1);
}
const extra=[];
for(let m=1;m<256;m++)
 if((m&(m-1))&&suitable(m,8))extra.push(m);
if(String(extra)!=="85,170" || !suitable(85,11) || suitable(85,12))
 throw Error('width-eight census');
```
