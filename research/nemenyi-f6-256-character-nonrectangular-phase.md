# A 256-character construction improves the F6 large-prime degree upper bound

For F6=B^16+1=274177·q, B=16 and q=67280421310721, the exact [four-fiber census](https://github.com/eliottcassidy2000/math/commit/94b5e24dca0ac6c7c8d202902b8900899d5b4d3e) has two nonrectangular affine types. No opposite-pair equality or three-term arithmetic progression occurs. Nevertheless a much longer barycentric relation supplies an explicit nonconstant polynomial of degree less than q−1. Thus we improve the upper endpoint to

    d_min <= 255(q−1)/256 = 67,017,607,164,975.

The existing lower bound ceil((q−1)/3)=22,426,807,103,574 is unchanged. This is not the exact first-entry degree.

## 1. The physical three-point relation

The four bit masks 162,6348,31092,40663 lie in the same residue fiber mod274177. Subtract the integer vertex of mask162, divide all differences by274177, obtaining the palette

    (0,1090781424,280330825968,4206121374209) mod q.

Let a=4206121374209, b=280330825968. Then *exactly*

    b−256a = −16q.

So translating the palette by −a yields compatible values 0, −a and b−a=255a mod q. The 256 barycentric weights are one copy of b−a and 255 copies of −a; they cancel without using an affine parallelogram or a three-term progression. The common lift is literal since the three labels belong to one translated binary antipodal cube.

## 2. Character polynomial

Set t=(q−1)/256=262814145745. Then

    f(X)=a Σ_(j=1)^255 X^(jt)  in F_q[X].

At X=0 this is zero. For every nonzero X, Y=X^t is a 256th root of unity. If Y=1 the sum is 255; otherwise the geometric series sums to -1. Thus the exact image is {0,255a,−a}, the translated three-label palette above, and the degree is exactly 255t. Every such primary polynomial phase gives a polynomial over the full Fermat modulus by multiplying by the complementary factor 274177; it varies solely on the large prime. The verification uses the actual polynomial values and an actual connected antipodal palette, not an arbitrary affine alphabet.

This is a general construction in a prime-coordinate alphabet: if it contains 0,u,v with u+(m−1)v=0 and m|(p−1), then the anchored function `−v Σ_(j=1)^(m−1) X^(j(p−1)/m)` uses only those values and has degree (1−1/m)(p−1). The long relation rather than a central square can support a degree saving.

## 3. Minimal short relation among the four-fiber types

The two canonical affine palettes are
    (0,1,12353291467773,67017607164977)
    (0,1,15184175702330,61782799335916).
For each anchor a, test nonnegative counts i,j,l of the three other palette values translated by -a. A nonzero combination with i+j+l<=2000 can sum to zero modulo q only as follows at minimum positive total:
- first palette, anchor 1: total257, count triples (0,256,1) and (1,0,256);
- first palette, anchor 12353291467773: total256, count triple (1,0,255);
- second palette, anchor 61782799335916: total257, (1,256,0).
No other anchor has a relation at total<=2000. In particular 256 is the shortest positive anchored relation in any four-fiber, confirmed by an exhaustive 2-dimensional integer loop using the unique modular solution for the third count, not a scan of q.

If a power-character construction uses a subgroup of size m<=256 and a polynomial G of degree <m on that subgroup with G(0) anchored at a permitted value, the constant coefficient equals the average of its m values. Its nontrivial palette counts must therefore make one of these relations. No such construction exists for m<256. At m=256 only the singleton-plus-255 distribution is possible, and its cyclic transform has every nonconstant coefficient nonzero. Thus the new construction is optimal within that small-character compiler, while unrestricted polynomials may have much smaller degree.

## Replay

```js
const q=67280421310721n,mod=x=>(x%q+q)%q;
function pow(a,k){let r=1n;for(;k;k>>=1n,a=a*a%q)if(k&1n)r=r*a%q;return r}
let a=4206121374209n,b=280330825968n,t=(q-1n)/256n;
if(b-256n*a!==-16n*q)throw Error("relation");
let root=pow(3n,t),hist=new Map(); // 3 primitive by the earlier Lucas certificate
for(let i=0n;i<256n;i++){
 let z=pow(root,i),s=0n,r=1n;for(let j=1;j<256;j++){r=r*z%q;s=(s+r)%q}
 let f=String(s*a%q);hist.set(f,(hist.get(f)||0)+1)
}
console.log(hist,String(255n*t));
let P=[[0n,1n,12353291467773n,67017607164977n],[0n,1n,15184175702330n,61782799335916n]];
for(let A of P)for(let a of A){
 let V=A.filter(x=>x!==a).map(x=>mod(x-a)),inv=pow(V[2],q-2n),
 b=mod(-V[0]*inv),c=mod(-V[1]*inv),best=2001,examples=[];
 for(let i=0;i<=2000;i++)for(let j=0;j<=2000-i;j++){
  let l=Number((BigInt(i)*b+BigInt(j)*c)%q),w=i+j+l;
  if(w&&w<=2000){if(w<best){best=w;examples=[]}if(w===best)examples.push([i,j,l])}
 }
 console.log(a.toString(),best,examples);
}
```

Archive links: [March Paley versus interval Dirichlet-kernel trace alternation](https://github.com/eliottcassidy2000/math/commit/9f13d334eef9254011cf6b6524d26ed3048718ab), [cyclic-deck exact named multiplicity](https://github.com/eliottcassidy2000/math/commit/140346d46fc20f1eff8a1c2ea869cc228ae016e2), [July shell-compensation degree fold](https://github.com/eliottcassidy2000/math/commit/176e365eeabd47fd3e08ddbec75e6072f29ab8d6). The core mechanism is exact multiplicity compensation: one rare value changes an otherwise constant clock, cancels the constant moment, and buys a whole dyadic factor in degree depth. This is a constructive nonrectangular phase, not evidence for any additional Fermat prime.
