# A fixed rational elliptic quotient, a free real sign, and simultaneous good reductions

The [explicit j=1 projection](https://github.com/eliottcassidy2000/math/commit/3103e82290086d0c3bea5e258a9a75d2400c8d1e) checks simple branch at 5 for one elliptic curve. The [full rational range construction](https://github.com/eliottcassidy2000/math/commit/33d2a0a73384bd9ca77028debdb8dc9e1c805db0) supplies real one-sheet projection centers. Here the elliptic quotient **itself** can be kept fixed while choosing a single signed-cover model with good reduction at *any prescribed finite set of good primes p≥5 of that elliptic curve*. This is not a theorem about its minimum conductor, simultaneously all primes, or prescribed Frobenius permutations.

Take a rational Weierstrass plane cubic E admitting an open set of one-sheet real projections with simple complex branch, as in the linked range proofs (choose the one-oval real form). At a prime of good reduction, use a smooth short Weierstrass model via a local projective diagonal coordinate change if necessary. At each p≥5 such a model has a rational center off the cubic and off every geometric flex tangent. Projecting from it gives a cubic with six simple branch points. Ramification index three can occur only along a flex tangent, and two tangent points cannot share a line, by Bézout. For p≥11 this follows directly: the union of nine geometric lines has at most 9(p+1) rational points, and the cubic has at most 2p+1 by its Weierstrass equation. Their combined size is strictly below p²+p+1. At p=5,7 the exact finite census below covers every nonsingular short Weierstrass cubic. It also checks p=11 independently.

| p | nonsingular pairs (a,b) | fewest admissible centers |
|---:|---:|---:|
| 5 | 20 | 7 |
| 7 | 42 | 18 |
| 11 | 110 | 82 |

Weak approximation on the homogeneous coordinate vectors chooses a single rational projection center in the real open set and in the prescribed good p-adic open sets. For integral coordinates in the same charts, let P be the product of the named primes; take a large N≡1 mod P and round each coordinate of the desired real vector multiplied by N to the specified CRT residue, with error at most P/2. For different Weierstrass scalings add the local precisions required by their linear changes of coordinates; weak approximation gives the same construction after clearing denominators. The one-root curve in characteristic zero is unchanged, only its projection varies.

In a local chart where the center is a good integral vector, its nonzero cubic value is a unit. The projection is therefore given by a monic cubic in the fiber coordinate (a section of O(1) over the projective base). Its ordered-root scheme has smooth curve fibers: away from branch it is étale; at a simple discriminant zero there is an unramified third root, and the remaining two roots are locally a tame quadratic cover with a simple uniformizing parameter as discriminant. The characteristic is not two or three, so this is also the smooth local model after unramified base change at the prescribed prime. Each generic-fiber inertia transposition is disjoint from C₃ and the S₃ curve is connected, giving a free cyclic triple cover. The real projection ensures conjugation is free on ordered roots, giving the signed action over the real field. Thus this one model simultaneously has the requested good places without tuning E's j-invariant.

## Exact replay

For every projective center C off the cubic, complete C with the two standard coordinate vectors outside its first nonzero coordinate. Compute the discriminant in the fiber variable of F(TC+uV+W). It has homogeneous degree six in the direction coordinates; using u and homogenizing, degree at least five tests at most a simple root at infinity, while the Euclidean derivative gcd checks all finite roots. The code uses only prime-field operations.
```js
function census(p){
 const mod=x=>((x%p)+p)%p;
 const norm=a=>{a=a.map(mod);while(a.length&&!a.at(-1))a.pop();return a;};
 const plus=(a,b)=>norm(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0)));
 const sc=(a,s)=>norm(a.map(x=>x*s));
 const mul=(a,b)=>{if(!a.length||!b.length)return [];const c=Array(a.length+b.length-1).fill(0);a.forEach((u,i)=>b.forEach((v,j)=>c[i+j]+=u*v));return norm(c);};
 const inv=x=>{for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error("inverse");};
 const gcd=(a,b)=>{while(b.length){const c=[...a];while(c.length>=b.length){const s=c.at(-1)*inv(b.at(-1)),k=c.length-b.length;for(let j=0;j<b.length;j++)c[k+j]=mod(c[k+j]-s*b[j]);while(c.length&&!c.at(-1))c.pop();}a=b;b=c;}return a;};
 const pts=[];for(let i=0;i<3;i++)for(let a=0;a<(i<=1?p:1);a++)for(let b=0;b<(i===0?p:1);b++)pts.push(i===0?[1,a,b]:i===1?[0,1,a]:[0,0,1]);
 function times(a,b){const c=Array.from({length:a.length+b.length-1},()=>[]);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=plus(c[i+j],mul(a[i],b[j]));return c;}
 function sum(a,b,s){return a.map((v,i)=>plus(v,sc(b[i],s)));}
 let seen=0,min=Infinity,record;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(mod(4*a*a*a+27*b*b)){
  let ok=0;seen++;
  for(const C of pts){
   const [x,y,z]=C;if(!mod(y*y*z-x*x*x-a*x*z*z-b*z*z*z))continue;
   const J=[0,1,2].filter(i=>i!==C.findIndex(x=>x));
   const L=C.map((c,i)=>[[+(i===J[1]),+(i===J[0])],norm([c])]);
   const [X,Y,Z]=L;
   let [D0,D1,D2,D3]=sum(sum(sum(times(times(Y,Y),Z),times(times(X,X),X),-1),times(times(X,Z),Z),-a),times(times(Z,Z),Z),-b);
   const m=(...a)=>a.reduce(mul,[1]);
   const d=plus(plus(plus(sc(m(D2,D2,D1,D1),1),sc(m(D3,D1,D1,D1),-4)),
      plus(sc(m(D2,D2,D2,D0),-4),sc(m(D3,D3,D0,D0),-27))),sc(m(D3,D2,D1,D0),18));
   const dd=norm(d.slice(1).map((x,i)=>x*(i+1)));
   if(d.length>=6&&gcd(d,dd).length===1)ok++;
  }
  if(ok<min){min=ok;record=[a,b];}
 }
 return {p,seen,min,record};
}
for(const [p,expected] of [[5,7],[7,18],[11,82]]){
 const c=census(p);
 if(c.min!==expected || c.seen!==p*p-p)throw Error(JSON.stringify(c));
}
```
