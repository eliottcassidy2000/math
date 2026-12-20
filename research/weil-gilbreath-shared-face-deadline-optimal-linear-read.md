# Exact linear read budgets for a shared-face Gilbreath deadline

[Erdős's shared-face compression](https://github.com/eliottcassidy2000/math/blob/5e1b8d394dd9a02d456a3d9bd1b03baf59a9d5fb/research/erdos-gilbreath-shared-face-compression-prefix-deadlines.md) gives a count once some compressed coefficients are read. There are two different questions: how many fixed linear reads decide the deadline on **every** completion, and how many reads can certify the deadline on **one actual coefficient vector**. They can be five versus one on a genuine prime window.

## Liftable bad coefficients and optimal read width

Let P=x_C G(y)+Q, with deg Q≤|C|+1, and retain an address prefix D. The compressed affine coefficient q(y) is the XOR of Q over the shared face. For each q the least possible count in the prefix equals the number of addresses y with G(y)+q(y)=1 whose top face corner has entered the prefix. Equality is attained by the extremal representative Q=x_C q. Thus the compressed bad set B consists exactly of coefficient vectors permitting an extension which fails the deadline. The statements below concern certifying a **guarantee** for each q across its unread perturbations, not reconstructing the actual facing word.

For any bad set B⊂F₂^d, let S={v:B+v=B}. A fixed bank of linear reads decides B-membership exactly iff its kernel is contained in S: two vectors sharing the reads differ by a kernel vector, and every such vector must preserve the bad set. Conversely S is a subspace by closure of translations, so reading a quotient by S is sufficient. Hence the exact fixed-bank width is d−dim S. Equivalently S is the perpendicular space to the span of the Walsh characters with nonzero coefficients in the indicator of B. This follows because translating preserves the indicator precisely when it gives sign +1 on every nonzero character.

For an actual good vector q₀, a single chosen linear read can certify goodness iff q₀ lies outside the affine hull of B (with zero reads if B is empty). Indeed its measured hyperplane must avoid B, equivalently its complementary hyperplane contains all bad vectors. For the first-hit deadline, B is itself an affine solution space defined by q(y)=G(y) at the entered corners, so every good coefficient vector admits a one-read certificate. A universal fixed bank still needs the rank of that affine system. Later-hit bad sets need not be affine: they are unions of solution flats for the masks with too few charged hits.

## Consecutive-prime example

At [Hardy's common-variable window](https://github.com/eliottcassidy2000/math/blob/06516b01586e3bc838b40f443d08d55eb530ba56/research/hardy-gilbreath-two-cubic-plateau-exact-counter-menus.md), from 223,831 to 224,449, use the 32-site binary plateau at normalized depth 16. The facing polynomial's cubic monomial masks are 19 and 28: their common bit has mask 16. The top corners therefore lie in the second half. The compressed fixed part is G(y)=y₀y₁+y₂y₃. Encode an affine correction by the five-bit coefficient word (constant, y₀, y₁, y₂, y₃), low bit first. The actual coefficient word is 2.

| Required hits | Facing prefix length | Bad affine words | Optimal fixed bank | One sufficient read on the actual word |
|---:|---:|---|---:|---|
| 1 | 18 | 0,4,8,12,16,20,24,28 | 2 | y₀ coefficient is 1 |
| 3 | 26 | 0,4 | 4 | y₀ coefficient is 1 |
| 4 | 29 | 7 | 5 | constant coefficient is 0 |

For example at prefix 29 there is exactly one exceptional compressed word. Any fixed bank with a nonzero kernel conflates it with a good word. But for this particular prime window the named constant coefficient already excludes it. Without any coefficient read the fourth hit is guaranteed only at prefix 30. This is a finite local certificate, not a statement about prime-gap renewal or every prime-2 wall.

The [coarse dyadic fiber count](https://github.com/eliottcassidy2000/math/blob/477dbd910782a00cd911a5e641def9f0f809d22f/research/weil-gilbreath-dyadic-burst-quadratic-fiber-credit.md) likewise separates a shared phase from its individual marginals. [The Collatz–Pell one-bit clock](https://github.com/eliottcassidy2000/math/blob/b41ac28b6604ccb23245e0d550b6036bfe58c78f/research/collatz-pell-one-bit-adaptive-full-clock.md) offers a different case where the selected read is cheaper than a fixed bank. [The tournament pentagon mask](https://github.com/eliottcassidy2000/math/blob/b41ac28b6604ccb23245e0d550b6036bfe58c78f/research/gilbreath-period37-pentagon-fixed-xor-mask.md) records the contrasting single fixed parity obstruction.

```js
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
function zeta(a){a=a.slice();for(let b=1;b<a.length;b<<=1)for(let i=0;i<a.length;i++)if(i&b)a[i]^=a[i^b];return a;}
const P=[];for(let x=223831;x<=224449;x++)if(prime(x))P.push(x);
let a=P.slice(1).map((x,i)=>(x-P[i])/2);
for(let i=0;i<16;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
const right=zeta(a.slice(1,-1).reverse()), left=zeta(a.slice(1,-1));
const q=zeta(right), C=16;const qA=[0,1,2,4,8].reduce((s,x,i)=>s|(q[x|C]<<i),0);
const G=x=>+((x&3)===3)^+((x&12)===12);
const Q=(b,x)=>pop(b&((x<<1)|1))&1;
const r=Array.from({length:17},(_,L)=>{
 const w=Array.from({length:32},(_,b)=>Array.from({length:L},(_,x)=>G(x)^Q(b,x)).reduce((a,b)=>a+b,0));
 const sw=[];
 for(let K=1;K<=6;K++){
   const bad=w.map(x=>+(x<K)),pers=Array.from({length:32},(_,b)=>b).filter(b=>bad.every((x,i)=>x===bad[i^b]));
   const rank=5-Math.log2(pers.length),cnt=bad.reduce((a,b)=>a+b,0);
   sw.push([rank,cnt,bad[qA]]);
 }
 return [L,Math.min(...w),w[qA],sw];
});
if(P.length!==51||a.length!==34||a.slice(1,-1).some(x=>x!==0&&x!==1)||q.flatMap((x,i)=>x&&pop(i)>=3?[i]:[]).join()!=="19,28"||qA!==2)throw Error("prime chart");
for(const [L,K,expected,rank] of [[2,1,"0,4,8,12,16,20,24,28",2],[10,3,"0,4",4],[13,4,"7",5]]){
 const b=Array.from({length:32},(_,i)=>i).filter(i=>Array.from({length:L},(_,x)=>G(x)^Q(i,x)).reduce((a,b)=>a+b,0)<K);
 if(b.join()!==expected||r[L][3][K-1][0]!==rank)throw Error([L,K,b,rank]);
}
console.log([r[10][0],r[10][1],r[10][2],r[13][0],r[13][1],r[13][2]]);
```
