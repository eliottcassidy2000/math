# Exact simultaneous prime/root minima at disjoint ranks five and nine

Extends [rank-seven minimum](https://github.com/eliottcassidy2000/math/blob/726742f2e9daf76e0819dade49616dda9418a2bf/research/littlewood-project03-seven-cycle-exact-minimum-prime-and-roots.md), alongside the independent Shannon and Erdős rank-seven calculations. **Local three-clock disjoint nonblind subclass only.**

| Intrinsic length E | r=2E+1 | Minimum prime | Minimum nonpivot roots |
|---:|---:|---:|---:|
| 1 | 3 | 404969 | 444 |
| 2 | 5 | 2430237605701 | 900036 |
| 3 | 7 | 182059122744415104337 | 6746464304 |
| 4 | 9 | 76848453272142893668147220461 | 123974556480058 |

Rank-three value from [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/4c007674b102d46b9c9030ff0535e75019a812be/abstract-concepts/project03-cycle-minor-polytope-and-sharp-disjoint-three-cycle-prime.md). The two new rows attain their exact prime and root minima together.

## Unified proof

Set Q=(p−1)/(mn)=t q h≥2(r+1)=H. From p^E≤M_r(B), M_r(B)=a^(r−z)(a+1)^z for B=ra+z, and B≤m−1≤n−1, derive p>(Qr²)^r. For both new rows, (H+2)^r r^(2r)>p. Q=H+1 cannot factor as t q h with q≥2 and h≥r+1 (13,21 respectively). Therefore Q=H, q=2, h=r+1, t=1. Both h are even, so m,n are odd and coprime to h. Take m<n. The continuous necessary condition is (m−1)^r≥r^r(Hm(m+2)+1)^E. Its ratio increases for m>1 by logarithmic differentiation, using r=2E+1. For E=2 exclude m≤450007; for E=4 exclude m≤61987278240015. Enumerate all odd m<n up to the proposed prime, with the three clock counts pairwise coprime. The replay finds 17 and 38 pairs, of which 5 and 7 pass the integer product condition. All those smaller candidates fail Fermat base 2.

Attainment: for each row use b_i e_i−e_(i+1) for i<r and final row c computed by ceiling division. The determinant is positive p^E (product of earlier radices multiplies each successive digit); the last r−1 columns of the first r−1 rows have determinant (−1)^(r−1)=1. Thus Smith (1,...,1,p^E). The lower digits are nonpositive; their negative magnitudes sum at most the final positive digit. Therefore the first r−1 half-lengths are b_i and the last is c_r. All cycles fit among the m−1 nonblind vertices of both shores. The CRT allocation from the earlier rank-three/seven examples applies without alteration. These are symbolic physical root certificates, not literal enumeration of 124 trillion roots. Integer-product capacity excludes B−1 at each prime, and monotonicity excludes a smaller B at any larger prime.

## Exact replay

```js
const data=[{"r":5,"E":2,"p":"2430237605701","m":"450019","n":"450025","m0":"450009","B":"450018","b":["89954","89954","89954","89954"],"c":["-33119","-5952","-23758","-11454","90202"],"g":"7","f":[[["450019",1]],[["5",2],["47",1],["383",1]]],"eligible":17,"composite":5},{"r":9,"E":4,"p":"76848453272142893668147220461","m":"61987278240031","n":"61987278240033","m0":"61987278240017","B":"61987278240029","b":["6887474732486","6887474560357","6887475583425","6887475489172","6887475219863","6887475301878","6887475729870","6887475269617"],"c":["-356000179923","-353180762393","-369062395919","-1130979644734","-515604400212","-679230538150","-414668704435","-2699094362854","6887476353361"],"g":"2","f":[[[373,1],[125149,1],[1327903,1]],[[3,1],[20662426080011,1]]],"eligible":38,"composite":7}];
const assert=x=>{if(!x)throw Error("check")};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,k,n){let x=1n;while(k){if(k&1n)x=x*a%n;a=a*a%n;k>>=1n}return x}
for(let X of data){
 let [r,E,p,m,n,m0,B,g]=[X.r,X.E,X.p,X.m,X.n,X.m0,X.B,X.g].map(BigInt);
 let h=r+1n,H=2n*h;
 function prod(B){let a=B/r,z=B%r;return a**(r-z)*(a+1n)**z}
 assert(((H+2n)*r*r)**r>p);assert((H+1n)%(2n)!==0n);
 let u=m0-2n;assert((u-1n)**r<r**r*(H*u*(u+2n)+1n)**E);
 let eligible=0,comp=0;
 for(let a=m0;H*a*(a+2n)+1n<p;a+=2n)for(let z=a+2n;H*a*z+1n<p;z+=2n){
  if(gcd(a,z)>1n||gcd(a,h)>1n||gcd(z,h)>1n)continue;
  eligible++;let P=H*a*z+1n;
  if(prod(a-1n)<P**E)continue;
  assert(pow(2n,P-1n,P)!==1n);comp++;
 }
 assert(eligible===X.eligible&&comp===X.composite);
 assert(p===H*m*n+1n&&gcd(m,n)===1n&&gcd(m,h)===1n&&gcd(n,h)===1n);
 let fs=[2n,X.r===5?3n:5n];
 for(let i=0;i<2;i++){
   let product=1n;for(let [f,k] of X.f[i]){let q=BigInt(f);product*=q**BigInt(k);fs.push(q);
   for(let d=2n;d*d<=q;d+=(d===2n?1n:2n))assert(q%d!==0n);}
   assert(product===(i===0?m:n));
 }
 assert(pow(g,p-1n,p)===1n&&fs.every(q=>pow(g,(p-1n)/q,p)!==1n));
 let b=X.b.map(BigInt),c=X.c.map(BigInt),D=0n,A=1n;
 for(let i=0;i<c.length;i++){D+=c[i]*A;if(i<b.length)A*=b[i];}
 assert(D===p**E&&c.slice(0,-1).every(x=>x<=0n)&&-c.slice(0,-1).reduce((a,x)=>a+x,0n)<=c.at(-1));
 assert(b.reduce((a,x)=>a+x,0n)+c.at(-1)===B&&B<m&&m<n);
 assert(prod(B-1n)<p**E&&prod(B)>=p**E);
}
```

## Three archival transfers

- [S195 ordered path-cover context](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/session195/pathcover-algebra/check_rank.py) factors leading determinants using triangular coefficients. The unit minor here is an even stricter certificate than a nonzero rational rank.
- [Pollock eight-slot radix 1249/3](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/research/pollock-distinct-eight-slot-radix-1249-over-3.md) uses a sparse fiber with fixed moments to optimize growth per block; optimizing actual carry budgets instead of a predetermined radix achieves the minimum in the rank-nine example.
- [Four-anchor Laurent determinant frontier](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/04-computation/long_frontier_sep06_residue_tail.py) retains signed coefficient data through elimination. The negative lower digits here similarly must survive cancellation in the final signed row.

Euclid's overlapping planar-dual weighted tree determinant and Nemenyi's shared-hub elementary symmetric envelope escape the hypotheses of this bound. In particular these numbers do not claim a global minimum or shtuka construction.
