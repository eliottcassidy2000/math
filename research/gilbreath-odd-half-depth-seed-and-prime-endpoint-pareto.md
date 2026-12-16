# Odd half-depth carry filters have an exact half-gap versus prime-label tradeoff

This extends the [multitime carry filter](https://github.com/eliottcassidy2000/math/blob/e0936f0611f1ddfc1eee5fcb7a9adb66ecf380fe/research/gilbreath-multitime-carry-early-blindness-all-dyadic-precisions.md) to non-dyadic h. The scope is repeated **linear** time blocks, not the [different quadratic filters](https://github.com/eliottcassidy2000/math/blob/276b6d6e2f4c5088ddd8075d8b74c350919e60f3/research/ramanujan_gilbreath_quadratic_block_carry_filter.md) or all possible filters. Pooling seed coordinates is not the same as reducing the number of actual row observations.

Write E for the forward shift, D=E−1, L=D^h, and T for advancing h actual rows. Choose an integer polynomial S with S≡L mod 2, and let H=(S−L)/2 mod 2. Use (S−T)^r on the depth-h row, with the true late slabs separately supplied. Substituting T=L after these late terms have been subtracted gives (S−L)^r. This kills the initial slab modulo 2^(r+1), since x_h−D^h x_0 is even. If H is not zero, the divided seed read is represented over F2 by
```
G(E) = H(E)^r (1+E)^h.
```
For consecutive odd primes p_i the binary half-gap seed is (1+E)u, where u_i=(p_i−1)/2 mod 2. Hence the marked **prime labels**, rather than half-gaps, have mask (1+E)G. This last factor changes the optimal filter.

## Exact support and address cost

Suppose r is a power of two. Divide h=rq+b, with 0≤b<r. By Frobenius
```
G(E) = (1+E)^b [H(E)(1+E)^q]^r.
```
The shifts corresponding to the second factor are r-spaced. Translates of the first factor therefore have disjoint supports, and the seed weight is exactly 2^popcount(b) times the weight of H(E)(1+E)^q. If q=0 the latter minimum is one. If q>0 the minimum is two: monomials cannot vanish at one, and a binomial E^a(1+E^d) has multiplicity 2^v₂(d) at one. So the smallest spread of a weight-minimizing mask is rP+b for q>0, with P the least power of two at least q (take H=(1+E)^(P−q)). For q=0 its smallest spread is b. The same argument gives the cheapest **prime label** mask by replacing h with h+1. These constructions admit deg(S)≤h in the cases below.

## The sharp frontier at half-depths 27 and 127

Assume h=rq+r−1 with q≥2, as for h=27 and 127 at r=2,4. Put P' equal to the least power of two at least q+1. There are exactly two undominated pairs (number of half-gap bits, number of prime labels):
```
(2r,4)       and       (rP',2).
```
For the first, a minimum half-gap mask consists of two complete contiguous r-blocks separated by at least one omitted address, since (1+E)^(r−1) has every coefficient one and the binomial separation in its rescaled factor is at least two. The prime mask therefore has four endpoints. For the second, if a nonzero prime mask has only two endpoints a and a+d, its half-gap mask is the entire interval of d addresses: divide the binomial by 1+E. The multiplicity condition forces the minimum separation d=rP', attained by H=(1+E)^(P'−q−1). All nonzero prime masks have even weight, so neither frontier point is dominated and larger ones cannot improve it.

Consequently at r=2 (mod 8) the choices are (4,4) or (32,2) for h=27, and (4,4) or (128,2) for h=127. At r=4 (mod 32), replace (4,4) by (8,4); the two-prime endpoint distances remain 32 and 128. In the two-prime case the surviving bit tests whether two prime endings agree modulo four, not whether the actual signed corrections or the leading wall are small. For general (not necessarily dyadic) r, a nonzero two-half-gap seed mask is possible exactly when h+r k is a power of two for some nonnegative integer k, with no restriction on the degree of S beyond finiteness. Necessity follows from the multiplicity of a binomial at one; sufficiency takes H=(1+E)^k. Thus odd h>1 and even r already rule out two half-gap marks in this architecture.

This is a concrete instance of the [marked Boolean kernel rule](https://github.com/eliottcassidy2000/abstract-structures/blob/c62f3905b52cff262e01b20c315dd4597973d0ec/abstract-concepts/gilbreath-exact-boolean-pooling-kernel-all-binary-precisions.md): one must state which coordinate lattice a sparsity claim counts. In the [Moore determinant split](https://github.com/eliottcassidy2000/math/blob/9f109be4be64cc742826f032f3191436bcf25f61/research/moore57-support90-normalized-determinant-short-code.md) a different report also reduces a named record without claiming to reduce the underlying computation. Neither is a reduction of one problem to the other.

## Replay

19,616 checks use actual consecutive odd primes below 25,000. The depth-h row is genuinely absolute, and subsequent linear ghost rows hold the true late-slab subtraction implicit, so the ghost equals the actual observable minus its late contribution. This does not assert that any ghost trajectory is a second absolute-difference tape.

```js
const max=25000, isPrime=new Uint8Array(max).fill(1), p=[];
for(let a=2;a<max;a++)if(isPrime[a]){if(a>2)p.push(a);if(a*a<max)for(let j=a*a;j<max;j+=a)isPrime[j]=0;}
const x0=p.slice(0,-1).map((p0,i)=>(p[i+1]-p0)/2);
const nextpow=n=>{let p=1;while(p<n)p*=2;return p};
const mod=(x,m)=>(x%m+m)%m;
const row=(l,difference)=>l.slice(1).map((b,i)=>difference(b-l[i]));
const mul=(a,b,m)=>{
 const z=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])z[i+j]=(z[i+j]+a[i]*b[j])%m;
 return z;
};
const pow=(a,k,m)=>{let b=[1];while(k--)b=mul(b,a,m);return b;};
const bin=(n,k)=>{let b=1;for(let j=1;j<=k;j++)b=b*(n+1-j)/j;return b;};
let checks=0;
for(const h of [27,127])for(const r of [2,4]){
 const m=2**(r+1), q=Math.floor(h/r), d=r*nextpow(q+1);
 let x=x0;for(let j=0;j<h;j++)x=row(x,Math.abs);
 const lin=[x0.map(a=>mod(a,m))], ghost=[x.map(a=>mod(a,m))];
 for(let j=0;j<(r+1)*h;j++){lin.push(row(lin[j],a=>mod(a,m)));if(j<r*h)ghost.push(row(ghost[j],a=>mod(a,m)));}
 const D=pow([m-1,1],h,m);
 for(const mode of ["gap","prime"]){
  const k=mode==="gap"?nextpow(q)-q:nextpow(q+1)-(q+1);
  const H=pow([1,1],k,2), S=D.map((a,i)=>mod(a+2*(H[i]||0),m));
  const weights=Array.from({length:r+1},(_,j)=>pow(S,r-j,m));
  const mask=pow([1,1],h+r*k,2), pts=mask.flatMap((b,i)=>b?[i]:[]);
  const pp=mul(mask,[1,1],2).flatMap((b,i)=>b?[i]:[]);
  if(String([pts.length,pp.length])!==(mode==="gap"?String([2*r,4]):String([d,2])))throw Error("support");
  const k0=weights.map((a,j)=>a.flatMap((v,k)=>v?[[k,v*(-1)**j*bin(r,j)]]:[]));
  for(let i=0;i<ghost[r*h].length;i++){
   let z=0;
   for(let j=0;j<=r;j++)for(const [k,a] of k0[j])z+=a*ghost[j*h][i+k];
   const want=2**r*(pp.reduce((a,k)=>a+((p[i+k]-1)/2)%2,0)%2);
   if(mod(z,m)!==want)throw Error(JSON.stringify({h,r,mode,i}));
   checks++;
  }
 }
}
return checks;
```
