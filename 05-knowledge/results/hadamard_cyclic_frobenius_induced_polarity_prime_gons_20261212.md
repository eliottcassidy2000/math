# A full rotation twist makes the odd direction polygon a physical induced cycle

This takes the [projective prime-gon descent](https://github.com/eliottcassidy2000/math/commit/054e6db662a7a7b41e4d089affa4f4d20f244cd3) back to the actual anchor graph. Outside the pentagon case, arbitrary distinct directions need not give an induced normalized cycle. But any full rotation twist does, at every odd length.

## Normalization and exclusion of all extra chords

Given an odd cycle of distinct directions, choose representatives x_i and set v_i=t_i x_i by requiring det(v_i,v_(i+1))=1. The scalar equations are t_i t_(i+1)=1/det(x_i,x_(i+1)). Going once around determines t_0^2 uniquely, hence t_0 uniquely in characteristic two. A semilinear projectivity of the directions lifts uniquely to a determinant-preserving semilinear map after scalar normalization, and by uniqueness of the t_i it permutes the v_i in the same way.

The determinant-one anchor graph is C4-free: for two independent vectors x,y a common neighbor solves the two independent linear equations det(x,z)=det(y,z)=1, giving at most one. If x and y are distinct parallel vectors the equations are incompatible. Suppose an anchor automorphism rotates the ordered vertices by a step prime to the length. If offset h were an extra chord, all its translates would be chords. Then 0,1,1+h,h would give a four-cycle using the unit and h steps (four distinct indices because h is not 0 or +/-1). Contradiction.

Thus the twist fixed counts from projective directions carry over *without any loss from chord tests*. This includes twists where the guard is defined over a small fixed field as an unlabelled class, but its labels require a genuinely larger field.

## Exact rotation-twist counts at prime length

Let l>=5 be an odd prime, sigma=Frobenius^k on F_(2^f), Q=2^gcd(f,k), and L be the order of sigma there. Consider a nonidentity rotation of the l labels. If l divides L, its mixed fixed-point count on ordered normalized guards modulo SL2 is
```
(Q^l-Q) / (Q(Q^2-1)).
```
Indeed the projective descent proof gives the l conjugates of one exact-degree-l point in P^1 over F_Q, modulo PGL2(F_Q). The determinant normalization and C4 obstruction above guarantee that all candidates remain physical. Over F_(2^l) the count per unsigned step on dihedral geometric classes is (2^l-2)/(6l): there is no geometric order-l rotation because 2^l is 2 mod l, not +/-1. A reflection combined with a full Frobenius twist would give a second reflection, hence a geometric rotation. So each fixed class accounts for exactly l normalized tuples at a specified signed step, with reversal accounting for the negative step.

If l does not divide L, raising the mixed condition to L forces the geometric rotation itself. The remaining sigma-fixed ordered classes lie over F_Q. A determinant-one rotation acts by a matrix M of order l. Such matrices exist iff l divides Q-1 or Q+1, in the split or nonsplit torus respectively, and have (l-1)/2 conjugacy classes by their primitive eigenvalues paired with inverses. The centralizer is transitive on starting vectors v with det(v,Mv)=1: in the split case this is one nonzero product equation in two eigen-coordinates, and in the nonsplit case it is one nonzero norm equation in the quadratic extension. Thus the fixed count is (l-1)/2 in those fields and zero otherwise.

The determinant reading of the geometric family is the finite-field trace recurrence. With eigenvalues lambda,lambda^-1 and det(v,Mv)=1, its k-step determinant is
```
s_k = (lambda^k + lambda^-k)/(lambda+lambda^-1),
s_(k+1) = (lambda+lambda^-1)s_k + s_(k-1),
s_0=0, s_1=1.
```
It gives another proof that s_k=1 only at k=+/-1 modulo l. The first field for this geometric clock is 2^d where d is the least positive exponent with 2^d=+/-1 mod l. At a Fermat prime 2^(2^n)+1 this first exponent is 2^n. The same exponent occurs for every odd prime factor of the corresponding Fermat number, so this torus criterion does not decide Fermat primality.

## Literal display

For l=5,7,11,13 and Q=2 the normalized fixed counts at one signed step are 5,21,341,1365; the counts per unsigned step are 1,3,31,105. In particular the 21 at length seven is a literal count of normalized induced guards, not a claim about tournament Hamiltonian paths. The replay builds every Frobenius cycle over these fields, explicitly scales the vectors, rejects any extra determinant-one chord, and counts both quotients independently.

```js
function test(l){
 const q=1<<l,deg=x=>31-Math.clz32(x);
 function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
 let f=0;for(let p=q+1;p<2*q;p+=2){
  let yes=true;for(let g=2;g<1<<((l>>1)+1);g++)if(rem(p,g)===0){yes=false;break;}
  if(yes){f=p;break;}
 }
 if(!f)throw Error('field');
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=f;}return z;}
 function pow(a,k){let z=1;while(k){if(k&1)z=mul(z,a);a=mul(a,a);k>>=1;}return z;}
 const inv=Array.from({length:q},(_,a)=>a?pow(a,q-2):0);
 const sq=a=>mul(a,a), repr=new Set(), all=new Set();
 const i3=(2*(q-1)+1)/3;
 function chart(P){
  const C=mul(P[2]^P[0],inv[P[2]^P[1]]);
  return P.slice(3).map(x=>mul(mul(x^P[1],inv[x^P[0]]),C)).join(',');
 }
 for(let a=2;a<q;a++){
  const P=[a],t=[pow(a^sq(a),q-1-i3)];
  for(let j=1;j<l;j++){P.push(sq(P[j-1]));t.push(sq(t[j-1]));}
  if(new Set(P).size!==l)throw Error('orbit');
  for(let i=0;i<l;i++)for(let j=0;j<i;j++){
   const d=mul(mul(t[i],t[j]),P[i]^P[j]);
   if((d===1)!==(i-j===1||i-j===l-1))throw Error(['extra chord',l,a,i,j]);
  }
  repr.add(chart(P));
  const W=[];
  for(const s of [1,-1])for(let z=0;z<l;z++)W.push(chart(Array.from({length:l},(_,i)=>P[(s*i+z+l)%l])));
  W.sort();all.add(W[0]);
 }
 if(repr.size!==(q-2)/6||all.size!==(q-2)/(6*l))throw Error('quotient');
 return {l,q,normalized:repr.size,oneUnsignedStep:all.size};
}
console.log([5,7,11,13].map(test));
```
