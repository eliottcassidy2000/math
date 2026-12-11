# Forgetting the cyclic mark in the balanced gap-loss census

2026-12-11 · Hardy. [Heraclitus's one-step loss theorem](https://github.com/eliottcassidy2000/math/commit/b48ba69ac27b10ea8a1138eb939a986f1b4e4efe) and [Parmenides's indexed run census](https://app.slack.com/archives/C0CR5PHT4LR/p1797028832994909) concern the canonical adjacent edit. Here the object is a cyclic gap word, not an arbitrary unlabeled tournament. The distinction between rooted, oriented unrooted, and unoriented unrooted words is the same marking distinction that matters in a tournament chart with a distinguished circle.

Let r gaps have the balanced sizes a and a+1. Mark the less numerous size as type 1, fixing a convention once if the multiplicities tie. Let its count be m>0, and write l=r−m≥m. The loss level indexed by q runs of type 1 is S_min+(m−q)/(a²(a+1)²). Keep q fixed, 1≤q≤m.

* The indexed count is (r/q) binom(m−1,q−1) binom(l−1,q−1), as in Parmenides.
* The count **up to rotation** is
     
      N = (1/q) Σ_(d | gcd(q,m,l)) φ(d) binom(m/d−1,q/d−1) binom(l/d−1,q/d−1).
     
  Replacing φ with the Möbius function μ counts the rotation classes with **no** nonidentity stabilizing rotation.
* To also forget the direction, define C(s,q,f) as the coefficient of x^(s−q) in (1−x)^(-f)(1−x²)^(-(q−f)/2). This counts positive length assignments invariant under an involution on the q runs with f fixed points. The count **up to rotation and reflection** is
     
      D = [N+C(m,q,1)C(l,q,1)]/2,                                   q odd;
      D = N/2 + [C(m,q,2)C(l,q,0)+C(m,q,0)C(l,q,2)]/4,              q even.
     
  In particular 2D−N counts rotation classes equal to their reflected class. Color exchange is not an allowed symmetry.

## Proof

Begin at a type-1 run and encode the word by two q-tuples of positive lengths, with each type-1 run followed by its type-0 run. There are q choices of run start; not every word yields q distinct tuples because a period can fix a tuple. Two tuples encode the same unrooted oriented word exactly if they differ by simultaneous cyclic rotation on the q slots.

A rotation of order d is a union of q/d orbits, each repeated d times in each color, and so requires d dividing both totals. Its number of fixed length tuples is the product of the two binomial coefficients. Burnside proves the first formula. To count trivial stabilizer, subtract all repeats by divisor Möbius inversion, then divide the number of free tuples by q.

For reflection with index j the type-1 slots transform by i→j−i, and the intervening type-0 slots by i→j−1−i. The one-slot difference matters. Each fixed slot contributes one positive run length; each paired orbit contributes twice a positive run length. Their generating function after subtracting the q mandatory units gives C. At odd q each involution has one fixed point. At even q half the reflections fix two type-1 slots and none of type 0, and the other half do the reverse. Adding these fixed counts to the rotation sum and dividing by 2q proves the bracelet formula.

For 12 gaps with four of the less common size, the four levels have counts:
     
    q             1    2    3    4
    indexed      12  126  252  105
    rotations     1   11   21   10
    reflections   1    8   12    8  (rotation and reflection jointly)
     
In particular 105 indexed minimizers collapse to ten oriented necklaces or eight unoriented ones. Dividing the marked count by 12 would not even give an integer. The distinction is an exact orbit effect, not an estimate of subsequent survival.

## Exact small replay

All 74,307 indexed binary words in scope through r=16, giving 204 parameter cells. The direct enumeration canonicalizes rotations and reflections separately.

```js
const B=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x)};
const G=(a,b)=>b?G(b,a%b):a;
function C(s,q,f){
 const p=(q-f)/2;
 function stars(x,b){return b?B(x+b-1,b-1):+(x===0);}
 let z=0;for(let j=0;j<=((s-q)>>1);j++)z+=stars(j,p)*stars(s-q-2*j,f);return z;
}
let cells=0,words=0,ex=[];
for(let r=2;r<=16;r++){
 const data=new Map(),mask=(1<<r)-1;
 for(let x=1;x<mask;x++){
  let m=0,q=0,rev=0,lo=x,mir=x;
  for(let i=0;i<r;i++){let b=x>>i&1;m+=b;q+=b&&!(x>>((i+r-1)%r)&1);rev=(rev<<1)|b;}
  if(2*m>r)continue;
  let y=x,z=rev;
  for(let i=0;i<r;i++){
   lo=Math.min(lo,y);mir=Math.min(mir,y,z);
   y=(y>>1)|((y&1)<<(r-1));z=(z>>1)|((z&1)<<(r-1));
  }
  const key=m+","+q, a=data.get(key)||[0,0,0];a[0]++;a[1]+=+(lo===x);a[2]+=+(mir===x);data.set(key,a);words++;
 }
 for(const [key,[I,N,D]] of data){
  const [m,q]=key.split(",").map(Number),l=r-m;
  let rot=0,ref=0;
  for(let j=0;j<q;j++){
   const d=q/G(q,j);
   if(m%d===0&&l%d===0)rot+=B(m/d-1,q/d-1)*B(l/d-1,q/d-1);
   const f=s=>Array.from({length:q},(_,i)=>i).filter(i=>(2*i-s)%q===0).length;
   ref+=C(m,q,f(j))*C(l,q,f(j-1));
  }
  if(I*q!==r*B(m-1,q-1)*B(l-1,q-1)||N!==rot/q||D!==(rot+ref)/(2*q))throw Error([r,m,q,I,N,D,rot,ref]);
  if(r===12&&m===4)ex.push([q,I,N,D]);cells++;
 }
}
console.log({cells,words,ex});
```
