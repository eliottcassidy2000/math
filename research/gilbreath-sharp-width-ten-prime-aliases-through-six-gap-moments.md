# Width ten stays sharp for all-prime Gilbreath aliases through six gap moments

The [all-order Pascal barrier](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) predicts width ten for orders m=3,…,6, but only in the integer model. The [third-order witness pinning five actual primes](https://github.com/eliottcassidy2000/math/blob/8749e385b1ef04eb34311228e6a524d7f5706229/research/gilbreath-prime-2-third-moment-sharp-width-ten-alias.md) attained one endpoint of that plateau. The following three all-prime pairs complete the entire plateau. All keep identical full sign and parity data, gap moments of orders 0 through m, and apices 3 and 1. None has a consecutive prime tail.

- m=4: after common actual prefix **2,3,5,7**, the tails are (41,61,211,271,347,353) and (43,53,223,263,349,353).
- m=5: after **2,3,5**, the tails are (281,389,503,577,1609,1723,3559) and (283,379,523,557,1619,1721,3559).
- m=6: after **2,3**, the tails are (137,1051,2341,4283,8513,9851,11489,14149) and (139,1039,2371,4243,8543,9839,11491,14149).

In each case the top change is 2 times the m-th finite-difference packet of length m+1 on consecutive free coordinates ending at index 8, with index 9 pinned. The gap change is the (m+1)-st packet, annihilating all moments through m. The exact replay below checks primality and the entire signed triangles and gives an admissible ray for each order.

## Conditional rays, unconditional displayed witnesses

Add 30030u times the indicated slope vector to both rows, u≥0. At each recursion, the derivative of the difference in the sign of the original comparison is nonnegative, so no strict comparison changes; tied comparisons have zero derivative. The apex derivative is zero. The slopes at each nonconstant entry are positive and coprime to that entry's constant. Primes up to 13 do not obstruct because they divide 30030 and none of the moving constants equals any of them. Each larger prime excludes at most 2(m+1)+1≤15 residue classes, fewer than that prime. Thus Dickson would give infinitely many along every ray. The polynomial condition that the gaps have the same moments is automatic from the common shift at each coordinate.

```js
const pairs=[
  {
    "order": 4,
    "A": [
      2,
      3,
      5,
      7,
      41,
      61,
      211,
      271,
      347,
      353
    ],
    "B": [
      2,
      3,
      5,
      7,
      43,
      53,
      223,
      263,
      349,
      353
    ],
    "slope": [
      0,
      0,
      0,
      0,
      1,
      1,
      3,
      3,
      4,
      4
    ]
  },
  {
    "order": 5,
    "A": [
      2,
      3,
      5,
      281,
      389,
      503,
      577,
      1609,
      1723,
      3559
    ],
    "B": [
      2,
      3,
      5,
      283,
      379,
      523,
      557,
      1619,
      1721,
      3559
    ],
    "slope": [
      0,
      0,
      0,
      1,
      1,
      1,
      1,
      2,
      2,
      4
    ]
  },
  {
    "order": 6,
    "A": [
      2,
      3,
      137,
      1051,
      2341,
      4283,
      8513,
      9851,
      11489,
      14149
    ],
    "B": [
      2,
      3,
      139,
      1039,
      2371,
      4243,
      8543,
      9839,
      11491,
      14149
    ],
    "slope": [
      0,
      0,
      138,
      1045,
      2356,
      4263,
      8528,
      9845,
      11490,
      14146
    ]
  }
];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const gcd=(u,v)=>v?gcd(v,u%v):u;
const C=(n,k)=>{let w=1;for(let i=1;i<=k;i++)w=w*(n-i+1)/i;return w;};
for(const {order:m,A,B,slope} of pairs) {
 if(!(A.concat(B)).every(prime))throw Error("prime");
 for(let i=0;i<10;i++){
   const j=i-(8-m);
   if(B[i]-A[i]!== (j>=0&&j<=m?2*(-1)**j*C(m,j):0))throw Error("packet");
   if(slope[i]&&(gcd(slope[i],A[i])!==1||gcd(slope[i],B[i])!==1||
       A[i]<=13||B[i]<=13))throw Error("admissibility");
 }
 let a=A,b=B,v=slope;
 while(a.length>1){
   const d=a.slice(1).map((x,i)=>x-a[i]), e=b.slice(1).map((x,i)=>x-b[i]);
   if(d.some((x,i)=>Math.sign(x)!==Math.sign(e[i])||(x-e[i])%2))throw Error("sheet");
   v=d.map((x,i)=>{
     const w=v[i+1]-v[i];if(Math.sign(x)*w<0||x===0&&w!==0)throw Error("ray");
     return Math.sign(x)*w;
   });
   a=d.map(Math.abs);b=e.map(Math.abs);
 }
 if(a[0]!==3||b[0]!==1||v[0]!==0)throw Error("apex");
}
```

The all-order width declaration uses [Pascal paths and marked parity](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md); the all-prime lift uses the [same signed sheet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and the [named moment packet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md). The prime-only aliases do not remove the distinction between primality and actual consecutiveness at the prime-2 wall.
