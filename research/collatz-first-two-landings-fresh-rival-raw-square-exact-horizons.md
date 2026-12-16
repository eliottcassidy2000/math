# Exact earliest fresh Collatz joins carrying a real raw square chord

Combine [fresh early-landing rivals](https://github.com/eliottcassidy2000/math/blob/39d1e537e4da444d0473805b2b877401a1ea2d71/research/collatz-early-fresh-join-ternary-compiler-7-10-16-23.md) with [Parmenides' raw-label square condition](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md). Use the positive shortcut, B=8^k m, n=B−5, k≥7, m>0 and m≡1 mod 8. The two early landings are y_j=3^j B/2^j−d_j with d_1=7, d_2=10. A fresh inverse tape starts with even inversion, ends at a positive rival z<n, and the additional mark requires **y_j+z to be an actual integer square**, not the sum of translated heights.

| Landing | B mod 3 | Ordinary least length | Least with 2-adic square guard | Least with a real square |
|---|---:|---:|---:|---:|
| first | 1 | 15 | 20 | **23** |
| first | 2 | 10 | 15 | **17** |
| second | 1 | 21 | 24 | **26** |
| second | 2 | 16 | 19 | **20** |

All minima are across m in the specified lane at *each fixed* k≥7. Infinitely many m attain the four right-column lengths. The extra condition does not say m is a square; requiring a square parameter as well is a separate quadratic/Pell constraint. Nor does a chord replace a certificate about first descent.

The shortest 2-adically valid choices fail by nonsquares at primes 7, 11, 103681, 11, respectively. Thus passing the 2-adic and ternary screens still does not settle the actual edge. The real-square witnesses are the following inverse tapes with their exact ordinary B-congruence:
```
first, lane 1:  00001010111111111101011     B = 945250 mod 4782969
first, lane 2:  00101111111101011           B = 48392 mod 177147
second, lane 1: 00000011011111111111111011  B = 21485998 mod 43046721
second, lane 2: 00001011111111111011        B = 3695 mod 531441
```

## Why the arithmetic test gives an actual integer edge

Write the rival from a tape of length L with h odd inversions as (aB+b)/(2^j3^h), a=2^L3^j. A contracting tape necessarily has h>j (the first inverse is even, and if h≤j its slope is at least two). Legal B form one class modulo 3^(h−j); integrality of the endpoint certifies all intermediate inverse divisions, since an earlier uncanceled factor of three cannot disappear at a later inverse. The dyadic condition and this ternary class combine to
```
B=B0 + 2^(3k+3)·3^(h−j)·u
```
for an integer u. On this ray, y_j+z is an arithmetic progression of common difference **2^(3k+3−j)(2^L+3^h)**. Thus the test for a real square is precisely whether its offset is a square residue modulo that modulus. For odd prime powers dividing 2^L+3^h the offset equals the constant term (b−d_j 2^j3^h)/(2^j3^h), with a unit denominator. For the 2-part, when the valuation of the constant term is below 17, the term depending on B vanishes through precision 19. This already decides whether the valuation is even and the odd unit is 1 mod 8. All tapes tested up to the first witness are in this range. There is no factor 3 in the square-progression modulus, so no additional ternary veto after choosing the actual inverse-word cylinder. Passing each prime-power square test gives a square-root class by CRT, and arbitrarily large squares in it give valid B and smaller positive rivals. This is a constructive arithmetic progression of square roots, not an inference that separately possible local roots produce a square at a prescribed seed.

The tape search reuses the [exact height and residue compiler](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-early-join-exact-coverage-and-positive-reference-obstruction.md), with the same verified affine pruning. The first-even inverse makes the incoming edge fresh. The 2-adic floor and odd-factor checks act on the fixed actual landing and actual rival together.

## Replay

```js
function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*inv((a/g)%r,r))%r+r)%r;good.push({l,w,R,r,h,a,b,d,z});}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v>=17)throw Error("precision");
 if(v%2||mod(c*D,8n)!==1n)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}
const goal=[[1,1,15,20,23,7],[1,2,10,15,17,11],[2,1,21,24,26,103681],[2,2,16,19,20,11]];
const S=[scan(7,3n,2n,26),scan(10,9n,4n,26)];
for(const [j,f,a,b,c,d] of goal){
 const A=S[j-1].filter(w=>w.r>1n&&w.R%3n===BigInt(f)).sort((x,y)=>x.l-y.l);
 if(A[0].l!==a)throw Error("ordinary horizon");
 let first=null,win=null;
 for(const w of A){const s=guard(w,j);if(s!==2n&&!first)first=[w.l,Number(s)];
  if(!s){win=w;break;}}
 if(first?.join()!==[b,d].join()||win?.l!==c)throw Error("square horizon");
}
```
