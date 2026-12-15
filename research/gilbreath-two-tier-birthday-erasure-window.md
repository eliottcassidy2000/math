# A second birthday factor near a dyadic erasure deficit

[Littlewood's birthday bound](https://github.com/eliottcassidy2000/math/blob/f5c4539171f3c394eb38cfcd7b34d2cc25f5b097/research/gilbreath-terminal-erasure-birthday-threshold.md) groups positions by residue classes. In the window a fixed number of cells below a dyadic width fraction, the shorter code can contribute another order-one recovery factor. The factor is different from that at the exact width fraction.

Let K and s ≥ 2 be powers of two, M=sK, and L=M−K/2−h for integer 0≤h≤K/2. Read one full M-age round with independent erasure probability x. Assume the incoming word is known and the suffix is binary. Let B(r,p)=(1−p)^(r−1)(1+(r−1)p), the probability of at most one erasure among r trials, and S(J,h;p) the recovery probability of the length-J code of deficit h with independent erasures of probability p.

Put y=[sx/(1+(s−1)x)]². The exact recovery probability is B(s,x)^K times a second factor. If h=0, that factor is (1−y)^(K/2). Otherwise put J equal to the least power of two ≥h and r=K/(2J). The factor is
```
B(r,y)^J · S(J,h; ry/(1+(r−1)y)).
```
If h=J, the shorter code is zero and S=1. Use continuity at conditioning events of probability zero.

**Proof.** Reduce by 1+w^K. In each residue group of size s, two erasures already hide a codeword, so all K groups must have at most one erasure. This costs B(s,x)^K. Conditional on passing, the K parity flags are independent with erasure probability sx/(1+(s−1)x). Their parity code has deficit K/2+h in length K. It is the doubled copy of the length-K/2 code of deficit h, so pair erasures collapse to probability y. For h=0 the code is full and all these effective erasures must be absent. Otherwise group by 1+w^J in the length-K/2 code and apply the same conditional calculation once more.

**Limit.** Fix s and h and let K→∞, Kx²→λ. The first factor tends to exp(−binom(s,2)λ). The second tends to exp(−s²λ/2) at h=0. For h>0 put ξ=s²λ/(2J). Then the second factor tends to
```
[exp(−ξ)(1+ξ)]^J · S(J,h; ξ/(1+ξ)).
```
In particular moving from h=0 to h=1 multiplies total limiting recovery by 1+s²λ/2. A change of one allowed suffix bit persists in the limit at the same erasure scale. This concerns raw read loss, not actual prime carry supply.

## Replay

768 comparisons against the ordinary binary-split calculation, including nondyadic offsets.

```js
function hist(w,L){if(L===0)return 1;if(w.length===1)return 1-w[0];
 const m=w.length/2,wide=L>m;let prob=1, z=[];
 for(let i=0;i<m;i++){let a=w[i],b=w[i+m];if(wide){prob*=1-a*b;z.push((a+b-2*a*b)/(1-a*b));}else z.push(a*b);}
 return prob*hist(z,L-(wide?m:0));}
function parity(s,x){return (1-x)**(s-1)*(1+(s-1)*x);}

let n=0;
for(let K of [4,8,16,32,64,128])for(let s of [2,4,8,16])for(let h of [0,1,2,3,5,9,17].filter(h=>h<=K/2))for(let x of [.01,.04,.10,.21,.50,.61]){
 const M=K*s, L=M-K/2-h, y=(s*x/(1+(s-1)*x))**2;
 let inner;
 if(h===0)inner=(1-y)**(K/2);
 else{
  const J=2**Math.ceil(Math.log2(h)), r=K/(2*J), p=(r*y)/(1+(r-1)*y);
  inner=parity(r,y)**J*hist(Array(J).fill(p),J-h);
 }
 const exp=parity(s,x)**K * inner;
 const got=hist(Array(M).fill(x),L);
 if(Math.abs(got-exp)>1e-12)throw Error([K,s,h,x,exp,got]); n++;
}
console.log(n);
```
