# A Lucas checksum gives the next bit at a first-odd address

In a half-gap cone take dyadic depth d=2^r≥2, first d inputs g_0,…,g_(d−1) even, and g_d odd. There is one odd path, along the right boundary. At fold ℓ and offset i let M_(ℓ,i) be the smaller of its two parents. Let B be the XOR of the second binary bits of these minima at gates for which i is a binary submask of d−ℓ. Let N count the odd-path gates at which the odd (right) parent is the smaller parent. Then
```
apex ≡ g_0 + g_d + 2g_(d/2) − 2N + 4B  (mod 8).
```
With the input residue word and whole odd-path direction record supplied, one extra addressed bit distinguishes 1 and 5. It summarizes 3^r named gate flags; it need not be available as one physical measurement. If only N mod 2 is retained, fold the low bit of floor(N/2) into B.

Proof: write |a−b|=a+b−2 min(a,b) and unroll with ordinary Pascal weights. Among the interior starting coefficients at dyadic depth only the midpoint has valuation one, and all its starting companions except the right endpoint are even. The starting contribution mod 8 is therefore g_0+g_d+2g_(d/2). Off the odd path, every minimum is even, so its weighted correction survives exactly at gates with odd Pascal weight, and all such odd weights act the same on that correction mod 8. On the path the Pascal weight is exactly 1, so the two bits of the minimum contribute its parity and its second bit. Sum the parity as N and the second bits as B. Lucas gives the gate count by summing 2^popcount(k) over 0≤k<d, which is 3^r.

In the [actual 1/5 consecutive-prime example](https://github.com/eliottcassidy2000/math/blob/9ecb700c1248dddf76166ecb288f98c9f2513474/research/gilbreath-first-odd-prime-wheel-aliases-before-and-after-sign-bit.md) the direction words and midpoint residue agree, so B is the first differing register. This still is not an absolute bound on the integer height, and it does not settle the prime-2 wall.

```js
function bit8(g){
 const d=g.length-1;let x=g.slice(),B=0,N=0;
 for(let ell=1;ell<=d;ell++){
  const k=d-ell;
  for(let i=0;i<=k;i++)if((i&k)===i){
   const a=x[i],b=x[i+1],m=Math.min(a,b);
   B^=(m>>1)&1;if(i===k&&b<a)N++;
  }
  x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 }
 const r=(g[0]+g[d]+2*g[d/2]-2*N+4*B)%8;
 if((r+8)%8!==x[0]%8)throw Error('mod 8');
 return [N,B,x[0]];
}
const a=bit8([2,4,42,2,7]), b=bit8([2,28,18,2,7]);
if(a[0]!==b[0]||a[1]===b[1]||a[2]!==1||b[2]!==5)throw Error('prime alias');
for(let d of [2,4,8,16,32,64])for(let j=0;j<100;j++)
 bit8(Array.from({length:d+1},(_,i)=>2*((j*j+7*i*i+51*i*j+i)%147)+Number(i===d)));
```
