# The full semilinear orbit count of affine guard pentagons

Extend the [determinant chart](https://github.com/eliottcassidy2000/math/commit/7f63d8f4142d2b50f6d693bd200ac423940d379a) and [Paley's geometric symmetry count](https://app.slack.com/archives/C0CR5PHT4LR/p1797078870632969). The Frobenius quotient has twisted orbits, not just shorter-field determinant tuples.

For q=2^f, write Q=2^d and l=f/d for each d dividing f. Define
```
B(Q)   = (Q-2)(Q-3)
R(Q,l) = Q^2+1            if 5 divides l,
         2 [d even]       otherwise
S(Q,l) = Q^2-Q-2          if l is even,
         Q-2              if l is odd.
```
The number of all-affine guard orbits under the full semilinear anchor group is
```
sum_(d|f) phi(f/d) [ B(2^d) + 4 R(2^d,f/d) + 5 S(2^d,f/d) ] / (10 f).
```
For q=2,4,8,16,32,64,128,256 this gives 0,1,2,8,22,74,234,838. Here the q=2 chart is empty.

## The five-point dictionary

An ordered affine guard has five distinct directions in P^1(F_q): every two of the five plane vectors have nonzero determinant. Conversely, choose ordered distinct directions and representatives v_i. Normalize by scales t_i to make consecutive determinants one, so t_i t_(i+1) det(v_i,v_(i+1))=1. An odd cycle determines t_0^2 uniquely and the squaring map is bijective, giving exactly one guard on these directions. All nonconsecutive determinants are then nonzero and different from one, as in the determinant chart. Modding out by SL2 on vectors corresponds to modding out by PGL2 on directions (the determinant-one representative exists uniquely by scalar normalization). This dictionary commutes with the dihedral action and Frobenius. In particular the parameter set (a,b), a,b outside {0,1}, ab != 1, is the moduli of ordered distinct five points on a projective line.

## The three fixed-point mechanisms

For sigma=Frobenius^k, let d=gcd(f,k), with d=f when k=0. Its order is l and its fixed field has Q elements.

* Identity dihedral element: sigma fixes the two parameters individually, so there are B(Q) options.
* Reflection: conjugate to the map (a,b)->(b,a), hence b=sigma(a) and sigma^2(a)=a. If l is odd, a=b lies in F_Q and there are Q-2 choices. If l is even, a lies in F_(Q^2), and ab is its norm. The nonzero choices excluding norm one number (Q^2-1)-(Q+1)=Q^2-Q-2. This automatically removes 1.
* A nontrivial rotation with 5 not dividing l: raise the fixed condition to power l. The geometric rotation must itself fix the guard, so its labels are all equal and satisfy r^2+r+1=0. These contribute exactly when the two cube roots of unity lie in F_Q, giving 2[d even].

It remains to explain the nontrivial rotation when 5 divides l. A fixed moduli point is sigma^5-fixed, and therefore lies in E=F_(Q^5). Sigma restricts to a generator of Gal(E/F_Q). Represent the point by an ordered quintuple. Its fixed condition says that sigma sends each point to a common projective transform of its cyclically shifted counterpart. Composing sigma with the inverse of that projectivity gives a semilinear map which cyclically shifts the five points. Its fifth iterate is identity in PGL2 because it fixes three distinct points. Using the unique determinant-one lifts in characteristic two, the fifth iterate of the corresponding semilinear map on E^2 is identity as well.

Finite-field descent now gives a basis in which that semilinear map is just sigma on entries. For an explicit argument, if F is the semilinear action, the vectors sum_(j=0)^4 F^j(a v) are fixed. If they failed to span over E, a nonzero linear functional annihilating them would annihilate v for every v, by linear independence of the five field automorphisms applied to a. Thus there is an E-basis of fixed vectors. In that basis the first projective point must have exact degree five over F_Q; it determines all four others by the specified shift. There are Q^5-Q choices. Two descended quintuples are equivalent precisely by PGL2(F_Q): an equivalence and its sigma image agree on the five points, hence on the projective line. This action is free. The fixed-point count is therefore (Q^5-Q)/(Q(Q^2-1)) = Q^2+1. Averaging these three counts proves the formula.

At q=32 the semilinear count 22 is not obtained by merely dividing 102 geometric orbits by five or by adding smaller-field guards. Exactly two geometric orbits are Frobenius-fixed; neither has an F2 representative. Their Frobenius actions have the two distinct pentagonal step types, +/-1 and +/-2. Indeed each rotation twist has five fixed normalized tuples, and reversal interchanges the two signs; a mirror on such a tuple would create two mirrors after applying the twist, forcing a monochromatic guard, absent over F32.

## Replay

The code constructs the exact fields, tests the individual identity/rotation/reflection fixed counts and independently traverses the full semilinear action through F256.

```js
const deg=x=>31-Math.clz32(x);
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
function test(f){
 const q=1<<f;
 let poly;
 for(let p=q+1;p<q+q;p+=2){
  let ok=true;for(let t=2;t<1<<((f>>1)+1);t++)if(rem(p,t)===0){ok=false;break;}
  if(ok){poly=p;break;}
 }
 if(!poly)throw Error('irreducible');
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;};
 const inv=Array(q).fill(0);
 for(let a=1;a<q;a++)for(let b=1;b<q;b++)if(mul(a,b)===1){inv[a]=b;break;}
 const seen=new Set(),id=(a,b)=>a*q+b;
 const data=[];
 for(let a=2;a<q;a++)for(let b=2;b<q;b++)if(mul(a,b)!==1)data.push([a,b]);
 const rot=(a,b)=>[mul(1^b,inv[1^mul(a,b)]),a];
 const frob=(a,k)=>{for(let i=0;i<k;i++)a=mul(a,a);return a;};
 function same(a,b,c,d){return a===c&&b===d;}
 function gcd(a,b){return b?gcd(b,a%b):a;}
 let sum=0,orbits=0,sl=0;
 for(let k=0;k<f;k++){
  const d=gcd(f,k),Q=1<<d,l=f/d;
  const B=(Q-2)*(Q-3),R=l%5?2*Number(d%2===0):Q*Q+1,S=l%2?Q-2:Q*Q-Q-2;
  let actual=[0,0,0];
  for(const [a,b] of data){
   const x=frob(a,k),y=frob(b,k);
   if(same(a,b,x,y))actual[0]++;
   if(same(a,b,...rot(x,y)))actual[1]++;
   if(same(a,b,y,x))actual[2]++;
  }
  if(String(actual)!==String([B,R,S]))throw Error(JSON.stringify({f,k,actual,want:[B,R,S]}));
  if(k===0)sl=(B+4*R+5*S)/10;
  sum+=B+4*R+5*S;
 }
 for(const [a,b] of data)if(!seen.has(id(a,b))){
  const W=[[a,b]];seen.add(id(a,b));orbits++;
  for(let i=0;i<W.length;i++){const [x,y]=W[i];for(const [c,d] of [rot(x,y),[y,x],[mul(x,x),mul(y,y)]])if(!seen.has(id(c,d))){seen.add(id(c,d));W.push([c,d]);}}
 }
 if(orbits!==sum/(10*f))throw Error('orbit count');
 console.log({f,q,sl,semilinear:orbits});
}
for(let f=1;f<=8;f++)test(f);
```
