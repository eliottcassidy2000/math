
# Reciprocal trace flags extend the weighted irreducible-path bound

[Euler's trace-prefix proof](https://github.com/eliottcassidy2000/math/commit/f32c00ab89e7c4626ad88ba0e615167959a150b7) guarantees a symmetric weighted path for every irreducible degree d over an even field of size Q≥d. A reciprocal pairing of the short and long flags improves this to **d up to (2 log 2−o(1))Q** as a sufficient range. The statement is about the existence of a tridiagonal matrix with all subdiagonal weights nonzero, not the exact first failure above this range. At Q=2, the independent [Cattell–Muzio construction](https://dspace.library.uvic.ca/bitstream/handle/1828/9439/Cattell_KevinMichael_PhD_1995.pdf#page=124) is much stronger.

## An exact finite test and count lower bound

Given d≥2, put a=floor((d+1)/2), b=d−1−a, and r=1−1/Q. For b≥1 every irreducible f of degree d has at least

    [Q^d (r^a+r^b) − (Q^d−1)]/(Q−1)

weighted paths on the fixed ordered support (use the bound only when positive). In particular the numerator is positive for (Q,d)=(4,5),(8,11),(16,22), beyond Q≥d. For each fixed ε>0 it is positive for large Q whenever d≤(2 log 2−ε)Q.

## The two flag readings

Let θ be a root of f in E=F_(Q^d), and V_i=span(1,θ,…,θ^(i−1)) over F_Q. For t∈E* define

    B_t(x,y)=Tr(t x y / f'(θ)).

In the power basis the Gram prefix is Hankel. Interpolation gives Tr(θ^k/f'(θ))=0 for k<d−1 and 1 for k=d−1: these sums of conjugate contributions extract the coefficient of degree d−1. Thus the trace annihilator of V_i is V_(d−i)/f'(θ), first by degree and then by dimension. The B_t-orthogonal complement of V_i is exactly t^(-1)V_(d−i). Restriction to that complement is therefore the trace form B_(t^(-1)) on the shorter space. Since the whole form is nonsingular,

    V_i is nonsingular for B_t  iff  V_(d−i) is nonsingular for B_(t^(-1)).

The involution here is literal inversion in the residue field once the derivative has been included in the normalization.

For uniform t∈E, every trace moment list of length at most d is uniform, by trace nondegeneracy and independence of 1,θ,…,θ^(d−1). The first j nonsingular Hankel prefixes ask for 2j−1 moments. Conditional on success through j−1, the new bottom-right moment appears linearly, with coefficient the preceding nonzero determinant. Exactly one value fails, independent of the other newly exposed moment. Thus for 2j−1≤d, the number of t passing every prefix through j is exactly Q^d r^j; for j≥1 none is t=0. Among nonzero t, the a lower prefixes and b reciprocal lower prefixes therefore give two sets of sizes Q^d r^a and Q^d r^b; for b=0 the latter count should instead be Q^d−1. For b≥1 their intersection is at least the numerator above. For b=0 use the exact first count Q^d r^a instead (giving Q paths at d=2 and Q(Q−1) at d=3). Every prefix is then nonsingular by reciprocity.

For each good t, orthogonalize the power flag and normalize its pivots (all nonzero field elements have unique square roots). Multiplication by θ is self-adjoint, preserves the tridiagonal band in this flag, and all successive subdiagonal entries are nonzero by degree. Conversely the ordered path basis recovers the trace functional; scaling t gives precisely one path. For example a path with initial coordinate e₁ has unique Krylov basis 1,evaluated θ,…, and once e₁ is normalized its moment functional is fixed. Thus dividing the good-t count by Q−1 is legitimate.

The two half-flags are not assumed independent. Independence would give an attractive stronger bound, but the only coupling used here is the exact inversion and the worst-case intersection inequality.

## Replay

The script uses coefficient extraction instead of explicitly summing conjugate traces. It verifies the reciprocal identity and all exact short-prefix counts in several small fields, and constructs and checks actual full flags at degrees 11 over F₈ and 22 over F₁₆. The larger checks are finite witnesses; the universal guarantee is the count above.

```js

const P={2:3,4:7,8:11,16:19};
let seed=741425;
const rand=q=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%q;
function setup(Q){
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=P[Q];}return z;}
 function inv(a){for(let i=1;i<Q;i++)if(mul(a,i)===1)return i;throw Error('inv');}
 function trim(a){while(a.length&&a.at(-1)===0)a.pop();return a;}
 function mod(a,f){a=a.slice();const h=inv(f.at(-1));for(let j=a.length-1;j>=f.length-1;j--){if(!a[j])continue;const b=mul(a[j],h),s=j-f.length+1;for(let k=0;k<f.length;k++)a[s+k]^=mul(b,f[k]);}return trim(a);}
 function pmul(a,b,f){if(!a.length||!b.length)return [];const w=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)w[i+j]^=mul(a[i],b[j]);return mod(w,f);}
 function power(a,k,f){let c=[1];while(k){if(k&1n)c=pmul(c,a,f);a=pmul(a,a,f);k>>=1n;}return c;}
 function pgcd(a,b){while(b.length){const c=mod(a,b);a=b;b=c;}return a;}
 function ffind(d){
  let v=d,D=[];for(let p=2;p<=v;p++)if(v%p===0){D.push(d/p);while(v%p===0)v/=p;}
  for(let z=0;z<5000;z++){
   const f=Array.from({length:d},()=>rand(Q)).concat(1);if(f[0]===0)continue;
   let x=[0,1],ok=true;
   for(let j=1;j<=d;j++){x=power(x,BigInt(Q),f);if(D.includes(j)){const y=x.slice();y[1]=(y[1]||0)^1;if(pgcd(f,trim(y)).length!==1){ok=false;break;}}}
   if(ok&&x.length===2&&x[0]===0&&x[1]===1)return f;
  }
  throw Error('irreducible not found');
 }
 function marks(t,f){
  const d=f.length-1, m=[];
  for(let k=0;k<2*d-1;k++){m.push(t[d-1]||0);t=mod([0,...t],f);}
  return Array.from({length:d},(_,a)=>{
   const n=a+1,H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>m[i+j]));
   for(let c=0;c<n;c++){let p=c;while(p<n&&!H[p][c])p++;if(p===n)return false;[H[c],H[p]]=[H[p],H[c]];
    const b=inv(H[c][c]);for(let i=c+1;i<n;i++){const s=mul(H[i][c],b);if(s)for(let j=c;j<n;j++)H[i][j]^=mul(s,H[c][j]);}}
   return true;
  });
 }
 return {power,ffind,marks};
}
function test(Q,d,cap){
 const {ffind,power,marks}=setup(Q),f=ffind(d),D=BigInt(Q)**BigInt(d),sample=Math.min(Number(D)-1,cap);
 const exact=Number(D)-1<=cap, counts=Array(d).fill(0);let good=null;
 for(let j=1;j<=sample;j++){
  let v=j;const t=Array.from({length:d},()=>{if(!exact)return rand(Q);const x=v%Q;v=Math.floor(v/Q);return x;});
  if(t.every(x=>x===0))continue;
  const b=marks(t,f), r=marks(power(t,D-2n,f),f);
  for(let i=1;i<d;i++)if(b[i-1]!==r[d-i-1])throw Error("reciprocal flag");
  for(let i=0;i<d&&b[i];i++)counts[i]++;
  if(b.every(Boolean))good??=t;
 }
 if(exact)for(let i=1;2*i-1<=d;i++)if(BigInt(counts[i-1])!==BigInt(Q-1)**BigInt(i)*BigInt(Q)**BigInt(d-i))throw Error("prefix count");
 if(!good)throw Error("no example");
 return {Q,d,f,sample,exact,prefix:counts.slice(0,2),good};
}
console.log([[2,3,100],[4,5,2000],[8,4,6000],[8,11,100],[16,22,100]].map(a=>test(...a)));

```
