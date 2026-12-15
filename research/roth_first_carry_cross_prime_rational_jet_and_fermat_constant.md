# The first Roth carry splits into rational jets and one Fermat quotient

The [marked outer multiplier in the released Roth rows](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) reads the first Witt carry and its named low-order jets at a selected prime. This gives a coefficient-level comparison across primes at fixed rational head addresses: **every positive jet of fixed order has a common rational representative; the constant is one scaled Fermat quotient of a fixed rational unit.** These are two genuinely different normalization problems.

## Exact truncated identity

Take F in Z[X,Y], a fixed integral head pair (a,b) with ab≠0, and let f=F(a,b), A=a F_X(a,b), B=b F_Y(a,b). Define the first carry by the [released first higher graph formula](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116), in the convention
```
C_p(X,Y) = (F(X^p,Y^p) − F(X,Y)^p)/p mod p.
```
Work at odd p>J with p not dividing ab and, if f is nonzero, not dividing f. In the total-order-J truncated jet ring, put H=F(a+U,b+V). Then
```
C_p(a+U,b+V)−C_p(a,b)
 = A log(1+U/a) + B log(1+V/b) − f log(H/f) .
```
The last term is omitted if f=0 identically at the fixed address. The logarithms here are finite rational power series, cut off at total degree J; the equality is reduction mod p of their coefficients. Nothing uses a p-adic or real choice of logarithm. Rational head pairs are allowed by the same proof after excluding denominator primes. For integral heads the coefficients through order J admit the common denominator J!·|abf|^(J−1) when f≠0 (use J!·|ab|^(J−1) at a root, J≥1).

Indeed, for a positive-order T, (1+T)^p = 1+p log(1+T) modulo p² and terms of degree >J: binom(p,k)/p≡(−1)^(k−1)/k for 1≤k≤J<p. Applying this to a+U and b+V, Taylor expansion of F at (a^p,b^p) has only its linear terms left modulo p² after subtracting the constant. Their reduction after dividing by p is the first two logarithms. Applying the same identity to H/f gives the last one. If f=0 then H^p has order at least p, so it contributes nothing to the truncated formula.

The lightest transverse consequence is familiar in one variable: with t≠0 and f(t)≠0, the first derivative cancels. The next printed coefficient is (f′(t)^2/f(t)−f″(t)−f′(t)/t)/2. The formula goes through every fixed order, including mixed partials, and retains one fixed rational coefficient packet. The **named multiplicative flow** uses U=aT, V=0, so these are also rational representatives for its positive head jets; Frobenius powering at depth n is trivial on the resulting prime-field scalars. This does not add any orders to those already admitted by the actual multiplier window.

## Arithmetic constant: one unit, not a new matrix

For a p-unit v put q_p(v)=(v^(p−1)−1)/p mod p. For a fixed pair as above,
```
C_p(a,b)=A q_p(a)+B q_p(b)−f q_p(f),
```
again omitting the last term at an exact root. Use a^p=a+p a q_p(a) modulo p², substitute in F, and expand once. Choose a positive integer D clearing the rational coefficients A,B,f and let R=a^(D A)b^(D B) f^(−D f), dropping that factor at a root. At p not dividing D this is exactly D^(-1)q_p(R), because q_p is additive under multiplication of p-units. Thus the arithmetic residue is carried by **one fixed S-unit** supported at the primes in the heads and their form value. If R=±1 it is identically zero. In general this does not bound a common integer lift or establish independence of the Fermat quotients.

For example F=X³+Y³ at (1,1), on the named x-flow through total order two the positive coefficient is −9/4 at T², while the constant is −2 q_p(2). This illustrates the split even at one fixed projective address. The latter can encode the classical non-Wieferich issue: see [Silverman’s primary paper on the conditional infinitude](https://www.sciencedirect.com/science/article/pii/0022314X88900194). The formula does not assert any conjecture about its values across primes.

## Scope and repeatable check

The [compensated outer reads](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12bd8726fc0ab9bd4e0a4833a270d8972bcf60fa/sources/fermat-roth-outer-vertical-packets-and-mixed-jet-carry.md) identify a separate composition defect at total order p; the truncated logarithm above explicitly stops before that boundary. The [actual full multiplier window](https://github.com/eliottcassidy2000/math/blob/deb074f83b79a0b0c8addc7af737a3dab3bd13b6/research/absolute_shtuka_roth_original_terminal_full_multiplier_window_20261215.md) is what turns permitted evaluations into named terminal rows; reducing a rational jet coefficient does not authorize a new row or move the prime-selected point. Fixed-address coefficient compatibility does not yet glue an absolute higher lattice, and a changing selected address can change the S-unit.

The exact replay below expands the integral numerator before division and checks 16,164 coefficients in 804 prime/address/form cases. Four forms include an exact-root fixture.

```js
const zero='0,0', key=(i,j)=>i+','+j, ex=k=>k.split(',').map(Number);
const mon=(i,j,c)=>c?new Map([[key(i,j),c]]):new Map;
function add(a,b,c=1n){let r=new Map(a);for(let [k,v] of b){let z=(r.get(k)||0n)+c*v;if(z)r.set(k,z);else r.delete(k)}return r}
function mul(a,b,J){let r=new Map;for(let [ka,v] of a)for(let [kb,w] of b){let [i,j]=ex(ka),[s,t]=ex(kb);if(i+j+s+t<=J)r=add(r,mon(i+s,j+t,v*w))}return r}
function pow(a,n,J){let r=mon(0,0,1n);for(;n;n=Math.floor(n/2),a=mul(a,a,J))if(n%2)r=mul(r,a,J);return r}
function bin(F,x,y,J){let d=F.length-1,r=new Map;for(let i=0;i<=d;i++)r=add(r,mul(pow(x,i,J),pow(y,d-i,J),J),F[i]);return r}
let cases=0, coeffs=0;
for(let P of [5,7,11,13,17])for(let FF of [[1,0,0,1],[-1,0,0,1],[3,-1,2,1],[2,0,3,0,1]])for(let a=-4;a<=4;a++)for(let b=-3;b<=3;b++){
 const p=BigInt(P), A=BigInt(a), B=BigInt(b), mod=x=>(x%p+p)%p;
 if(!mod(A)||!mod(B))continue;let J=Math.min(P-1,5),F=FF.map(BigInt);
 const x=add(mon(0,0,A),mon(1,0,1n)),y=add(mon(0,0,B),mon(0,1,1n));
 const H=bin(F,x,y,J), f=H.get(zero)||0n, fx=H.get('1,0')||0n,fy=H.get('0,1')||0n;
 if(f&&!mod(f))continue;
 const powm=(a,n)=>{let r=1n;for(;n;n/=2n,a=mod(a*a))if(n%2n)r=mod(r*a);return r};
 const inv=a=>powm(a,p-2n);
 const fm=a=>a?(a**(p-1n)-1n)/p:0n;
 const q=add(bin(F,pow(x,P,J),pow(y,P,J),J),pow(H,P,J),-1n);
 let want=mon(0,0,A*fx*fm(A)+B*fy*fm(B)-f*fm(f));
 for(let i=1;i<=J;i++){
   const k=inv(BigInt(i))*(i%2?1n:-1n);
   want=add(want,mon(i,0,A*fx*k*powm(inv(A),BigInt(i))));
   want=add(want,mon(0,i,B*fy*k*powm(inv(B),BigInt(i))));
 }
 if(f){const U=add(H,mon(0,0,f),-1n);for(let i=1;i<=J;i++){const k=inv(BigInt(i))*(i%2?1n:-1n);want=add(want,pow(U,i,J),-f*k*powm(inv(f),BigInt(i)))}}
 for(let i=0;i<=J;i++)for(let j=0;j+i<=J;j++){let v=q.get(key(i,j))||0n;
 if(v%p||mod(v/p)!==mod(want.get(key(i,j))||0n))throw Error([P,FF,a,b,i,j]);coeffs++}
 cases++
}
console.log({cases,coeffs});
```
