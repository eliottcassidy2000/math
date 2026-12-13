# The exact prime-power degree of a marked tournament trace

On the named orientation cube of tournaments of order n, write F_t=tr(A^t) as the unique multilinear polynomial in unordered edge bits, with degree −∞ for zero. For a prime p, precision p^r with r≥1, and t=p^a u with p∤u, set d=u p^min(a,r−1). Whenever d≤n, the exact Boolean degree modulo p^r is:

| Regime | Degree |
| --- | ---: |
| d≤2 | −∞ |
| d≥3 odd | d−1 |
| d≥4 even, p^r divides 2d | d−1 |
| d≥4 even, p^r does not divide 2d | d |

The reduction to F_d mod p^r itself holds without d≤n. Hence for fixed p^r and p-free part u, trace powers stabilize along the entire tail of the p-multiplication ray; this is not a uniform low-degree statement across different u. On six vertices the sixth trace has degree 2, 5, 6 modulo 2, 4, 8 respectively, and is zero mod 3 but degree 6 mod 9. Unlike the [integral degree calculation](https://github.com/eliottcassidy2000/math/commit/4bfaa43c64c5ff72aa98d821446c98c2cf873721), this distinguishes losing a single layer by reversal from losing entire blocks of lengths to precision.

## Exact orbit reduction

Let P_j be the number of primitive length-j directed closed walks modulo rotation, where primitive means not a proper power and vertices may repeat. Pointwise on every tournament, a closed walk of minimal period j contributes precisely j rooted walks at every length divisible by j. Thus F_t=∑_{j|t} j P_j. This is an equality of integral multilinear polynomials because they are uniquely recovered from their values by Boolean-lattice inversion. Equivalently, repeating a word does not change its orientation indicator since every arc bit is idempotent. In particular terms with p^r|j vanish, and the remaining divisor set is exactly the divisor set of d, so F_t≡F_d modulo p^r. Also F_t−F_(t/p) is coefficientwise divisible by p^a for a≥1, as only divisors of full p-valuation a remain in the difference. P_1=P_2=0, since a tournament has no loops or directed digons.

## The two witnesses, and why they do not collide with shorter lengths

Each length-d orbit is a product of at most d distinct indicators. For a degree-d monomial the support has d distinct undirected edges. Every such contribution pairs with the reverse cyclic word. The signs of the top coefficients in that pair differ by (−1)^d, so the layer vanishes for odd d and every coefficient is a multiple of 2d for even d. Reversal cannot fix one of these cyclic words: distinct edges prevent any reflection from identifying two edge positions for d≥3. For the support of a simple d-cycle, its two traversals give coefficient ±2d when d is even; no other length-d traversal contributes, and shorter walks cannot have that support.

For a simple path with d−1 edges, a length-d walk containing its support must use exactly one more step. The path's two odd-degree endpoints in the undirected traversal multigraph force that last edge to join them. The resulting simple cycle has two orientations, but only one has constant term 1 on the closing edge omitted from the monomial. Hence the coefficient on the path support is ±d. A shorter closed walk cannot contribute to it: fewer than d−1 steps cannot cover it, and d−1 steps on that path would leave two odd vertices. Thus the coefficient ±d survives in every case where the top layer is absent. Since p^r∤d by construction, this proves the lower bounds.

The same path witness shows the coefficientwise Dold congruence is sharp: for 3≤t≤n and a≥1, (F_t−F_(t/p))/p^a contains a path coefficient ±u. More precisely, that normalized difference keeps the full-p-valuation primitive periods: it equals ∑_{e|u} e P_(p^a e). Möbius inversion in the p-free variable recovers u P_t from that bank, not from the unnormalized low-precision trace. The example explains why a periodic-orbit ledger and a rounded trace bank are different observations.

## Source transfer and scope

The [November prime-cycle archive](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/prime_cycles_gauss_chanpak_20261129/README.md#which-walks-give-the-euler-factors) retains primitive cyclic words and factors their zeta; [Artin–Mazur, On Periodic Points, p. 84](https://pdodds.w3.uvm.edu/files/papers/others/1965/artin1965a.pdf#page=4) organize fixed-point counts in the exponential generating log of the dynamical zeta. Here the shift on closed words supplies the exact periodic orbits and the Boolean idempotents make their multiplicities transparent coefficientwise. The simple-cycle and path witnesses then read the degree from that multiplicity. This concerns actual tournament adjacency powers on named Boolean coordinates, not arbitrary weighted entry variables, not averaging over a seam, and not the rank of a network's retained character bank. In particular it supplies no uniform bound for all t at fixed precision.

## Replay (Node.js)

All 32,768 six-vertex boards, 75 exact degree instances and 36 coefficientwise congruence instances. Power lengths extend to 24; degree assertions use the effective length bound d≤6, not t≤6.

```js
const n=6,T=24,L=10800,E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const N=1<<E.length,F=Array.from({length:T+1},()=>new Int32Array(N));
for(let b=0;b<N;b++){
  const next=Array.from({length:n},()=>[]);
  E.forEach(([i,j],k)=>{if((b>>k)&1)next[i].push(j);else next[j].push(i);});
  let A=new Int32Array(n*n),B=new Int32Array(n*n);
  for(let i=0;i<n;i++)A[i*n+i]=1;
  for(let t=1;t<=T;t++){
    B.fill(0);
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(const k of next[j])B[i*n+k]+=A[i*n+j];
    for(let k=0;k<n*n;k++)B[k]%=L;
    let tr=0;for(let i=0;i<n;i++)tr+=B[i*n+i];F[t][b]=tr%L;
    [A,B]=[B,A];
  }
}
const wt=new Uint8Array(N);for(let z=1;z<N;z++)wt[z]=1+wt[z&(z-1)];
for(let t=1;t<=T;t++)for(let k=1;k<N;k*=2)for(let b=0;b<N;b++)
  if(b&k)F[t][b]=(F[t][b]-F[t][b^k])%L;
let tests=0,congruences=0;
for(let t=1;t<=T;t++)for(const [p,R] of [[2,4],[3,3],[5,2]]){
  let u=t,a=0;while(u%p===0){u/=p;a++;}
  for(let r=1;r<=R;r++){
    const M=p**r,d=u*p**Math.min(a,r-1);
    const degree=d<3?-1:(d%2===1||(2*d)%M===0?d-1:d);
    if(d<=n){
      let actual=-1;
      for(let b=0;b<N;b++)if(F[t][b]%M)actual=Math.max(actual,wt[b]);
      if(actual!==degree)throw Error(JSON.stringify({t,M,d,actual,degree}));
      tests++;
    }
    if(r<=a){
      for(let b=0;b<N;b++)if((F[t][b]-F[t/p][b])%M)throw Error("orbit congruence");
      congruences++;
    }
  }
}
if(tests!==75||congruences!==36)throw Error("fixture count");
console.log({boards:N,tests,congruences});
```
