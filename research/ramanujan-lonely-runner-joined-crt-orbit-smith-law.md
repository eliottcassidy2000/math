# Joined physical runner masks can create torsion of any order

Extend the [two-runner triangle construction](https://github.com/eliottcassidy2000/math/blob/07d5443da1d0c94ed6bacdfe57335b0a34d204d9/research/littlewood-lonely-runner-joined-crt-mask-first-two-torsion-directions.md) from two speeds to R consecutive powers of one marked CRT multiplier. This yields an exact orbit-by-orbit Smith law. In particular every integer K≥2 appears as a nonunit invariant factor with arbitrarily large multiplicity, while **every single-runner input has saturated full column lattice**. The threshold varies in this construction; it is not a result at fixed radius 1/16.

## From physical times to a cyclic presentation

Take n≥2, m=2n+1, Q=mn and radius 1/(2n). Fix a unit u modulo n. The R speeds have CRT coordinates (1,u^j), j=0,...,R−1; take R no larger than the order of u so these speed residues are distinct. The bad product window has exactly m consecutive residues, because it is the strict centered interval |z|<m/2. Each mod-m row has one such product, and their mod-n residues run over every column. Thus each individual mask has one hit per row with every column represented, hence unit Smith factors only.

On a column orbit of u of length d, unions contain q=min(R,d) consecutive orbit slots; using u or its inverse just reverses orientation. Every orbit start is represented by a row. Duplicate rows do not change the integer row lattice.

Subtracting adjacent q-hit rows gives e_i=e_(i+q) in the quotient, so after imposing these difference relations the orbit has g=gcd(d,q) integer generators, one per class modulo g. Every original row becomes (q/g) times the sum of those generators. This primitive sum can be taken as part of an integral basis. Consequently the orbit contributes

```
Z^(g−1) ⊕ Z/(q/g).
```

Here Z/1 is trivial; when the entire orbit is covered, q=d and one gets only a free quotient. This row-difference proof is the consecutive-window case of the [companion-ring perspective of Noferini and Williams](https://doi.org/10.1016/j.jalgebra.2021.07.018): the two cyclic polynomials are t^d−1 and 1+t+...+t^(q−1). The odd triangles are exactly d=3, q=2. The finite arithmetic invariant is not an absolute shtuka or a statement about whether the whole runner set has a lonely time.

## Prescribing factors, including simultaneous mixed prime defects

For K≥2 take d=K+1, R=K, and an odd prime p≡1 mod d. Such a prime exists, for example by taking a prime divisor of the cyclotomic value Phi_d(d): no divisor divides d, and in characteristic prime to d the roots of Phi_d have exact order d. Choose u of order d mod p and lift the simple root of t^d−1 modulo p^a. For any nonzero residue x modulo p^a, u^j x cannot equal x for 0<j<d, since u^j−1 is a unit. Thus n=p^a has one singleton orbit and (n−1)/d orbits of length d. Their Smith factors include exactly (n−1)/d copies of K with no rank loss in characteristic zero.

For mixed defects on one clock take n=17·19=323, m=647, u=9, R=6. The two prime-axis orders are 8 and 9, and the actual speeds are (1,5177,51761,53055,64701,169515). Orbit lengths 1,8,9,72 occur with counts 1,2,2,4. Length 8 contributes one free direction and a 3-torsion direction per orbit; length 9 contributes two free directions and a 2-torsion direction per orbit; length 72 contributes five free directions per orbit. The total quotient is Z^26 ⊕ (Z/6)^2. Genuine mod-2 and mod-3 loss arises on different named orbits even though they pair into the same two invariant factors. The replay directly builds the physical CRT mask and checks ranks 295,295,297 modulo 2,3,5. This is an explicit contrast with the [joined time-bank Möbius rank](https://github.com/eliottcassidy2000/math/blob/d10e113d1409d8e94733525c2855c955504d9118/research/ramanujan-lonely-runner-physical-mask-completion-smith-rank.md), where loss came from zero coordinates, not divisibility. For a [named Frobenius power bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/power-incidence-order-shadow-and-named-cycle-types.md) the same distinction suggests marking source orbits before grouping torsion by invariant factor; the analytic transfer is not established.

```js
const n=323,m=647,Q=m*n,u=9,R=6,S=[];for(let j=0,x=1;j<R;j++,x=x*u%n)S.push(1+m*((x-1+n)%n));
const A=Array.from({length:m},()=>new Uint8Array(n));
for(let z=0;z<Q;z++)if(S.some(s=>{let t=s*z%Q;return 2*n*Math.min(t,Q-t)<Q;}))A[z%m][z%n]=1;
function rank(p){let B=A.map(x=>x.slice()),k=0;for(let j=0;j<n;j++){
 let i=k;while(i<m&&!B[i][j])i++;if(i===m)continue;[B[k],B[i]]=[B[i],B[k]];
 for(let h=k+1;h<m;h++)if(B[h][j]){const a=B[k][j],b=B[h][j];for(let t=j;t<n;t++)B[h][t]=(p*p+B[h][t]*a-B[k][t]*b)%p;}k++;
}return k;}
if([2,3,5].map(rank).join()!=="295,295,297")throw Error("ranks");
const seen=new Uint8Array(n),D={};for(let x=0;x<n;x++)if(!seen[x]){let y=x,d=0;do{seen[y]=1;y=y*u%n;d++;}while(y!==x);D[d]=(D[d]??0)+1;}
if(JSON.stringify(D)!=='{"1":1,"8":2,"9":2,"72":4}')throw Error("orbits");
```
