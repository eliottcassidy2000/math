# The Fermat offset fence is square-root sparse; seven high dyadic bands close

Let F_j=N=M²+1, M=2^m, m=2^(j−1), and write the square test as b²=2Mh−h²+1. The neighbor sieve in the discussion uses just h−1,h,h+1. Using the **whole** odd multiplication-table square fiber yields a uniform O(√H) bound for the number of offsets passing the exact square test in any interval of length H≥2, independently of j≥2. Separately, the two shallow Collatz charts mark seven high dyadic bands which contain **no** competing spinor for j≥4, except the known F5 point (a,b)=(20449,62264), with a=M−h the odd coordinate. Neither result supplies a second primitive orientation on a new Fermat rung.

## Whole-fiber larger sieve: the nonunit loss is bounded uniformly

For an odd prime p not dividing N, the number of admissible h residues is
```
ν_p = [p − χ_p(−1) + 1 + χ_p(N)]/2 ≤ (p+3)/2.
```
Shift h by M; the condition is that N−(h−M)² is a square, allowing zero. There are p−χ_p(−1) pairs on x²+b²=N (a split or nonsplit norm-one fiber), and 1+χ_p(N) points with b=0, which are counted singly. This refines the [old wedge distinction between whole products and diagonal root counts](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/README.md).

The bad primes dividing N cannot appreciably thin the sieve. By the [Fermat factor congruence](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf), p≡1 mod 2^(j+2) for j≥2, hence
```
∑_(p | N) log(p)/p ≤ log(N)/(2^(j+2)+1) = O(1)
```
with an absolute constant. Thus the denominator in [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) is at least 2 log Q−log H−O(1), uniformly in j: use 1/ν_p≥2/(p+3), the bounded bad-prime loss, and the standard Mertens sum of log(p)/p. Choose Q a sufficiently large absolute constant times √H. The sieve numerator is O(Q), proving the claimed uniform improvement. For completeness, its inequality follows by counting unordered pairs of offsets in the same residue class at p, weighting by log p, and comparing their summed weights with log of their differences, at most log H per pair. Cauchy–Schwarz gives at least (|A|²/ν_p−|A|)/2 agreeing pairs at each p. This is a bound on the sparse exact-square candidate set (indeed a necessary finite prime test), not on the number remaining if one checks only the neighbors.

## A literal shallow Collatz port for each odd offset

For j≥4, let 1<a<M be odd and b even with a²+b²=N. Since 16|2M, the parity square test forces h=M−a≡ε mod 8 for ε=1 or −1. Put h=8d+ε, and assume h>1 (h=1 would require b²=2M, impossible since M is a square). The [older marked center chart](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md) now has exactly these two physical ports:
```
x = 4d+ε       = (h+ε)/2,
y = 6d+ε       = (3h+ε)/4,
d = (h−ε)/8    = (y−ε)/6.
```
Thus (y−1)/6 and (y+1)/6 are the two integer readings at the **midpoint** y of the mod-8 table, not a mod-8-only divisibility statement for an arbitrary odd argument. The input x reaches y by the opposite sign with one halving. The odd factors of d have χ_ε2=+1, and those of x have χ_−ε2=+1 (write χ_ε2 for the character of 2ε). These are individual prime-power conditions, not mere signs of an aggregated multiplication permutation. As in the [marked Bott comparison](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md), one can tensor a *marked* operator with an identity without losing its original square-root row, but a stable class or an unmarked sign does not preserve those CRT rows. There is no claimed eight-step arithmetic period.

Let g=m/2−v₂(b). Since 0<h−ε<M, v₂(h−ε)+1<m+1, and comparison of the two terms 2Mh and 1−h² gives v₂(h−ε)=2v₂(b)−1. In particular g≥0. Define D=2^(2g+1) and h=M u/D+ε with u odd, 0<u<D. The normalized odd-square test and the other table port become
```
q² = L u(2D−u)+ε(D−u),     x=L u+ε,     L=2^(m−2g−2).
```
For m−2g−2≥3 the odd unit u must satisfy u≡−ε mod 8; its every prime has the d-port sign. These finite normalized labels are the residual information that the single mod-8 character and any unmarked Bott class omit.

## Exact seven-band replay

For j≥8, m is a multiple of 128. The nine listed primes have 2^128=1, so the L residues stabilize there. For g=0,…,6 the only cases left after their tests are
```
g=3: (u,ε)=(89,−1)
g=5: (1473,−1)
g=6: (2937,−1),(5047,+1),(7127,+1),(7327,+1).
```
The final named guards 3061, 43, 43, 241, 29, 7 respectively reject every power-of-two phase m. The replay also checks all possible normalized offsets at j=4,5,6,7 rather than applying a settled period at an early rung. It finds just the listed F5 orientation, in band g=5. Thus away from that exception, v₂(b)≤m/2−7 in this range of rungs; the odd coordinate is named rather than silently swapping the legs. The fact that the seven bands close is an exact finite modular proof **for those bands** and does not impose a uniform bound on the low-valuation remainder. It has no implication that there are exactly five Fermat primes.

```js
const P=[3n,5n,17n,257n,641n,65537n,6700417n,274177n,67280421310721n];
const covers=new Map([[89,3061n],[1473,43n],[2937,43n],[5047,241n],[7127,29n],[7327,7n]]);
const mod=(x,p)=>(x%p+p)%p;
function pow(x,n,p){let a=1n;for(x=mod(x,p);n;n>>=1n,x=x*x%p)if(n&1n)a=a*x%p;return a;}
function prime(n){if(n===2)return true;if(n<2||n%2===0)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const p of [...P,...covers.values()])if(!prime(Number(p)))throw Error("prime");
for(const p of P)if(pow(2n,128n,p)!==1n)throw Error("period");
function good(p,e){let r=p%8n;return r===1n||r===(e===1?7n:3n);}
function factors(n){let out=[];for(let p=3;p*p<=n;p+=2)if(n%p===0){out.push(BigInt(p));do n/=p;while(n%p===0);}if(n>1)out.push(BigInt(n));return out;}
function reject(g,u,e,L,p){
 const D=1n<<BigInt(2*g+1),U=BigInt(u),E=BigInt(e);
 const f=mod(L*U*(2n*D-U)+E*(D-U),p),x=mod(L*U+E,p);
 return (f!==0n&&pow(f,(p-1n)/2n,p)!==1n)||(x===0n&&!good(p,-e));
}
let stable=[];
for(let g=0;g<=6;g++){
 let D=2**(2*g+1),surv=[];
 for(let u=1;u<D;u+=2)for(const e of [1,-1]){
  if((u+e)%8||!factors(u).every(p=>good(p,e)))continue;
  if(P.some(p=>reject(g,u,e,pow(pow(2n,p-2n,p),BigInt(2*g+2),p),p)))continue;
  surv.push([u,e]);
  let p=covers.get(u);if(!p)throw Error("missing guard");
  let a=128n%(p-1n),seen=new Set;
  while(!seen.has(a)){
   seen.add(a);
   if(!reject(g,u,e,pow(2n,mod(a-BigInt(2*g+2),p-1n),p),p))throw Error("uncovered");
   a=2n*a%(p-1n);
  }
 }
 stable.push(surv);
}
if(JSON.stringify(stable)!=="[[],[],[],[[89,-1]],[],[[1473,-1]],[[2937,-1],[5047,1],[7127,1],[7327,1]]]")throw Error("stable census");
function root(n){
 let a=0n,b=1n;while(b*b<=n)b*=2n;
 while(b-a>1n){let c=(a+b)/2n;if(c*c<=n)a=c;else b=c;}
 return a*a===n?a:null;
}
let early=[];
for(let j=4;j<=7;j++){
 let m=2**(j-1),M=1n<<BigInt(m);
 for(let g=0;g<=6&&g<=m/2-2;g++){
  let D=2**(2*g+1);
  for(let u=1;u<D;u+=2)for(const e of [1,-1]){
   let h=(M/BigInt(D))*BigInt(u)+BigInt(e);
   if(h<=0n||h>=M-1n)continue;
   let b=root(2n*M*h-h*h+1n);if(b)early.push([j,g,String(M-h),String(b)]);
  }
 }
}
if(JSON.stringify(early)!=='[[5,5,"20449","62264"]]')throw Error("early census");
```
