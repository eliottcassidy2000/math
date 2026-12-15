# Count the endpoints that need four flips, rather than just the worst wheel

[Lagrange's three-or-four classification](https://github.com/eliottcassidy2000/math/blob/c984f31b8511fdf20ac8445d35302a2b5dd0890c/research/gilbreath-wheel-exact-three-or-four-sign-reset.md) identifies when every endpoint has a three-flip realization in a full odd wheel. Here is an exact arithmetic test for each endpoint, and a closed density on inert prime powers and mixed wheels with a split distinctness factor. The input endpoint is encoded by the first and second moments (S,Q) of distinct chosen phase positions. A zero phase can be removed without changing the target.

## An exact marked test on every odd wheel

For each prime power q dividing D define N_q as the number of ordered triples (x,y,z) mod q with the two moments, allowing repeats; T_q as the number of solutions to 6u²−4Su+S²=Q; and E_q as the number of solutions to 3u=S and 3u²=Q. Put N=∏N_q, T=∏T_q and E=∏E_q. Then the number of ordered triples of physically distinct phases **on the entire CRT wheel** is

    N − 3T + 2E.

Indeed each equality of two phases has T solutions; simultaneous equalities are exactly the E constant triples. Crucially the products are taken **before** subtracting: two entries may agree at one prime and be distinct on the full wheel. Every two-element set of nonzero phases is already represented by a distinct triple after adjoining zero. Singletons contribute the additional test Q=S². Thus an endpoint needs four flips if and only if Q≠S² and N−3T+2E=0, using the [four-flip existence theorem](https://github.com/eliottcassidy2000/each-problem/blob/798182b4386329ce31d676a7c78a1dc8d8a11ec3/gilbreath/odd-wheel-one-period-four-sign-reset.md) for odd D≥11. To distinguish the exact costs 0,1,2,3,4, start with the zero target, then test the singleton, then ask whether 2Q−S² has a *nonzero* square root mod D, then apply the triple test. A zero root alone would give two identical phases; using a nonzero nilpotent root on a composite wheel is allowed.

These local counts can be computed even at 3^a: N_q is the sum, over x, of the square-root counts of 2(Q−x²)−(S−x)² mod q, by eliminating y+z. For p≠3 put C=(3Q−S²)/6 mod p^a. Here N_q counts the centered Eisenstein norm x²+xy+y²=C, T_q is the square-root count for C/3, and E_q is 1 exactly when C=0. Writing v=min(v_p(C),a), the norm counts are:

| p | v<a | v=a |
|---|---|---|
| split | (v+1)(p−1)p^(a−1) | [a(p−1)+p]p^(a−1) |
| inert | (p+1)p^(a−1) if v even, otherwise 0 | p^(2 floor(a/2)) |

For a split prime diagonalize integrally to a product UV and count by v_p(U). For an inert prime a nonzero norm of valuation 2t forces x,y divisible by p^t; remove that common factor and prescribe a unit norm mod p^(a−2t). Its fiber size is (p+1)p^(a−2t−1) by the finite-field norm and one nonzero derivative at each lifting step. The two variables have p^(2t) free lift digits. For target zero the two variables must be divisible by p^ceil(a/2).

## Density in the inert cases

For an inert prime p≥11 at a=1, every C≠0 has a distinct realization because p+1>6. At C=0 only the constant triple is available and Q=S² only at S=0. Exactly p−1 endpoints need four. In contrast, for an inert power p^a, a≥2, **exactly the odd valuations of C require four**. Indeed for C=0 take a nonzero u divisible by p^ceil(a/2) and use the centered (u,0,−u). For nonzero even valuation 2t, T_q≤2p^t and (p+1)p^(a−1)>6p^t, so there is a distinct triple. Odd valuation precludes triples, and also the singleton because its centered C=S²/3 has even valuation or is zero. The exact fraction requiring four is therefore

    (1 − p^(−2 floor(a/2))) / (p+1).

For 3∤D, if D has a split p≥13 factor or 49|D, Lagrange's local distinctness construction ensures that every norm-admissible target has a globally distinct triple. The fractions above then combine across the inert factors by CRT: the overall four-flip fraction is one minus the product of the local admissible fractions. At inert exponent one that admissible fraction is 1 (the split factor supplies distinctness). This distinguishes an isolated inert prime's p−1 failures from an inert factor inside a mixed wheel.

Examples from exact checks: 10 of 121 endpoints need four for D=11; 100 of 625 for D=25; 99 of 1225 for D=35; 1,210 of 14,641 for D=121. The full test also counts 63 for D=15 and 1,425 for D=75, including their ramified factor. None of these is a composite-label or prime occurrence estimate.

### Exact replay
```js
const mod=(x,D)=>(x%D+D)%D;
function local(S,Q,p,a){
 const D=p**a,r=Array(D).fill(0);for(let x=0;x<D;x++)r[x*x%D]++;
 let N=0,T=0,E=0;
 for(let x=0;x<D;x++){
  N+=r[mod(2*(Q-x*x)-(S-x)**2,D)];
  T+=+(mod(6*x*x-4*S*x+S*S-Q,D)===0);
  E+=+(mod(3*x-S,D)===0&&mod(3*x*x-Q,D)===0);
 }
 if(p!==3){
  let C=0;while(mod(6*C-3*Q+S*S,D))C++;
  let v=0,b=C;while(v<a&&b%p===0){v++;b/=p;}
  const n=p%3===1?(v===a?(a*(p-1)+p)*p**(a-1):(v+1)*(p-1)*p**(a-1)):
         (v===a?p**(2*Math.floor(a/2)):v%2?0:(p+1)*p**(a-1));
  if(n!==N)throw Error("norm count");
 }
 return [N,T,E];
}
const output=[];
for(const [D,fac] of [[11,[[11,1]]],[15,[[3,1],[5,1]]],[25,[[5,2]]],[35,[[5,1],[7,1]]],[49,[[7,2]]],[65,[[5,1],[13,1]]],[75,[[3,1],[5,2]]],[91,[[7,1],[13,1]]],[121,[[11,2]]]]){
 let min=Array(D*D).fill(4);min[0]=0;
 for(let x=1;x<D;x++){min[x*D+x*x%D]=1;for(let y=x+1;y<D;y++){
  let q=(x+y)%D*D+(x*x+y*y)%D;min[q]=Math.min(min[q],2);
  for(let z=y+1;z<D;z++){q=(x+y+z)%D*D+(x*x+y*y+z*z)%D;min[q]=Math.min(min[q],3);}
 }}
 const hist=[0,0,0,0,0];
 for(let S=0;S<D;S++)for(let Q=0;Q<D;Q++){
  let N=1,T=1,E=1;
  for(const [p,a] of fac){const q=p**a,[n,t,e]=local(S%q,Q%q,p,a);N*=n;T*=t;E*=e;}
  const delta=mod(2*Q-S*S,D),pair=Array.from({length:D-1},(_,i)=>i+1).some(x=>x*x%D===delta);
  const k=S===0&&Q===0?0:Q===S*S%D?1:pair?2:N-3*T+2*E>0?3:4;
  if(k!==min[S*D+Q])throw Error([D,S,Q,k,min[S*D+Q]]);
  hist[k]++;
 }
 output.push([D,hist]);
}
console.log(output);
```
