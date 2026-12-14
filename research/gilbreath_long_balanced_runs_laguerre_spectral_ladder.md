# Long balanced Gilbreath runs have a Laguerre spectral ladder

[The atlas's Volterra transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/63d722b3620551a477780b919600ad8c4ffcec55/abstract-concepts/gilbreath-periodic-direction-volterra-span.md) identifies a period of (R^a L^a) with the positive loop V^a(V*)^a on L²[0,1], where V is integration from 0. [Kantor's growth proof](https://github.com/eliottcassidy2000/math/blob/40babd4abb010e94673590e822a36f6c91afd62f/research/gilbreath_periodic_direction_volterra_span_asymptotics_20261214.md) uses the dominant mode. The classical [Eveson rank-one asymptotic](https://jot.theta.ro/jot/archive/2003-050-002/2003-050-002-010.pdf) gives its zeroth-order scale. The corner in fact carries an entire hierarchy of successively weaker modes.

For every fixed j≥0, as the run length a→∞, the (j+1)st singular value satisfies
```
a! s_(j+1)(V^a) = j!/(2^(2j+1) a^j) · (1+O_j(1/a)).
```
After the input/output corner identifications below, the corresponding mode converges up to sign to the jth Laguerre polynomial at 2u times exp(−u), normalized in L². The signed corner eigenvalues alternate in sign; original singular values are nonnegative. For the positive period loop the first relative error multiplier is therefore 1/(16 a²)(1+O(1/a)) **per whole period**, not per comparison. More generally its (j+1)st eigenvalue divided by its first is (j!)²/(16^j a^(2j))(1+O_j(1/a)). This prices relaxation toward the dominant phase profile, not just tape growth.

## Proof

Change input y to v=a y and output x to u=a(1−x), using the L² isometries and extension by zero to the positive half-line. The operator corresponding to a! V^a becomes the symmetric corner kernel C_a(u,v)=(1−(u+v)/a)_+^(a−1) for a≥2. Restrict both variables to [0,a/4]: the removed Hilbert–Schmidt norm is exponentially small, since C_a≤exp(−(u+v)/2). On that square the exact factorization is
```
1−(u+v)/a = (1−u/a)(1−v/a) [1−uv/((a−u)(a−v))].
```
Set f_(a,l)(u)=u^l(1−u/a)^(a−1−l) on [0,a/4] and zero outside it. Truncate the binomial expansion of the bracket after degree J. The result is
```
C_a = Σ_(l=0)^J c_(a,l) f_(a,l)⊗f_(a,l) + O_HS(a^(−J−1)),
c_(a,l)= (−1)^l binom(a−1,l) a^(−2l).
```
For 0≤z≤1/9 the Taylor remainder of (1−z)^(a−1) is bounded by binom(a−1,J+1)z^(J+1). After restoring the factored weights, the remainder is bounded by the corresponding coefficient times f_(a,J+1)(u)f_(a,J+1)(v); these functions have bounded L² norms. For fixed l, f_(a,l) differs from u^l exp(−u) in L² by O_l(1/a): on the retained interval the logarithmic exponent differs from −u by O_l((u+u²)/a), with both exponentials bounded by exp(−u/2) for large a, and the remaining tail is exponential.

For the degree-J truncation, the product of its J+1 nonzero singular values is exactly the Gram determinant of f_(a,0),…,f_(a,J) times the product of |c_(a,l)|. Indeed in an orthonormal basis of their span its matrix is B diag(c) B*, and |det B|² is the Gram determinant. In the limit the ratio of successive Gram determinants is the squared norm of the monic degree-J polynomial for weight exp(−2u), namely (J!)²/2^(2J+1). This follows by scaling the ordinary Laguerre orthogonality: L_J(t) has leading coefficient (−1)^J/J! and squared norm 1 for weight exp(−t), from Rodrigues' formula and integration by parts. The Gram determinants have relative error O_J(1/a), and |c_(a,J)|=a^(−J)/J! ·(1+O_J(1/a)).

Induct on J. The lower singular values in the indexing order 1,…,J have their already determined leading terms also for the degree-J truncation, since the operator-norm truncation error is O_J(a^(−J−1)) and singular values are 1-Lipschitz in that norm. Divide the determinant product by those terms. The same remainder bound transfers the result for the (J+1)st singular value back to C_a. The inertia of the degree-J truncation equals that of diag(c) by congruence, so induction and the norm bound give the new signed mode the sign (−1)^J. Its eigenvector is within O_J(1/a) of the span of the truncated vectors, by projecting the eigen-equation outside that span and dividing by its eigenvalue. Orthogonality to the earlier modes then gives convergence to the next orthogonalized monomial times exp(−u). Squaring the singular spectrum gives the claimed positive-loop relaxation ratios.

## Numerical replay

Midpoint quadrature on the corner, with deflated power iteration, is a check of the first four signed coefficients, not the proof. Each output uses scaling a^j on mode j; the predicted signed limits are 1/2, −1/8, 1/16, −3/64.

```js
const N=400,h=12/N,dot=(x,y)=>x.reduce((s,u,i)=>s+u*y[i],0);
for(const a of [8,16,32,64,128]){
 const K=Array.from({length:N},(_,i)=>Float64Array.from({length:N},(_,j)=>
   h*Math.max(0,1-(i+j+1)*h/a)**(a-1)));
 const basis=[],vals=[];
 const run=x=>K.map(row=>dot(row,x));
 for(let l=0;l<4;l++){
   let x=Array.from({length:N},(_,i)=>Math.exp(-i*h)*(i*h)**l);
   for(let t=0;t<30;t++){
     for(const b of basis){const p=dot(x,b);x=x.map((u,i)=>u-p*b[i]);}
     const n=Math.sqrt(dot(x,x));x=x.map(u=>u/n);
     if(t<29)x=run(x);
   }
   basis.push(x);vals.push(dot(x,run(x))*a**l);
 }
 console.log(a,vals);
 if(a===128&&vals.some((z,i)=>Math.abs(z-[0.5,-0.125,0.0625,-0.046875][i])>0.002))throw Error('mode');
}
```

The fixed-index condition matters: the expansion is not uniform as j grows. Nor is a fixed run-length period the same limit as a single tape of finite width with a comparable run length. This is a transfer-operator statement for constant winner rows, not an occurrence theorem for prime gaps.
