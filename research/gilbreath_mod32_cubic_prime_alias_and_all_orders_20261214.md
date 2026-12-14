# Actual prime cones need a cubic ledger modulo 32

The [joint mod-16 ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) distinguishes independent and coexisting comparison marks. The [Collatz–Rule 90 card](https://github.com/eliottcassidy2000/abstract-structures/blob/7c971bcbcf7e4c8684a1e7c3eff446cc08ded1a5/abstract-concepts/collatz-adjacent-swaps-overlapping-rule90-mersenne-selector.md) gives a contrasting case in which disjoint paired edits remain exactly additive. The next wall precision exhibits a cubic alias on actual primes, and in the frozen model the hierarchy of interaction orders is strict at every order.

## Two consecutive-prime aliases

Start with the full (even) prime gaps outside the prime-2 wall. In backward wall order a gate at lane `j` on depth `a` has `m=1` when right minus left is negative. For half-gap source weights `h_i`, put `w_i=(-1)^(N-i) h_i`, masking unwanted sources to zero. Let `A_r` be the sum over all increasing chains of r marked gates of prefix and bridge binomials times the sourced suffix. Include `A_0=Σ binom(N,i)w_i`. Expanding the factors `1−2m` on each path gives the signed transported value
`2 A_0 − 4 A_1 + 8 A_2 − 16 A_3 (mod 32)`.
Thus the four relevant ledger entries have moduli `16,8,4,2` respectively. Each example below has strict comparisons throughout, with identical prime labels modulo eight within its pair.

| Source | Consecutive primes | Ledger | Exact value |
|---|---|---|---:|
| Whole, depth 3 | 22549, 22567, 22571, 22573, 22613 | (14,5,2,0) | 24 |
| Whole, depth 3 | 13757, 13759, 13763, 13781, 13789 | (14,5,2,1) | 8 |
| Gap at index 2, depth 4 | 1112623, 1112651, 1112653, 1112663, 1112677, 1112689 | (14,2,2,0) | −60 |
| Gap at index 2, depth 4 | 889391, 889411, 889429, 889439, 889453, 889481 | (14,2,2,1) | 20 |

For the named pair the full source itself is 10 in both tapes, and the signed coefficients are −6 and 2. The table matches the **aggregate** lower-order entries, not the full list of individual active bits or pair products. At depth 3 there are only three layers of gates, so that example is a whole-cone witness at the earliest depth where a cubic term can occur.

## A pure interaction of every order, on a frozen board

Fix any k≥1, set L=2^k−1 and N=(k+1)L. Take a path with k+1 successive blocks of L steps, alternating all-left and all-right. The k block boundaries are the only variable comparison gates. Keep all other gates flat and use only the even source of weight 2 at the path endpoint.

The coefficient of a subset of marked boundaries is a product of binomial path counts between successive retained boundaries, including wall and source. If every boundary is retained, every block is straight and the product is 1. If at least one boundary is dropped, some merged block has r consecutive elementary blocks, b of them right and r−b left, where 1≤b<r≤k+1. Its bridge coefficient is binom(rL,bL), with 2-adic valuation **exactly k**. To see this, the binary digit count of nL is k whenever 1≤n≤2^k: split it into upper part n−1 and lower part 2^k−n, whose k bits are complementary. The factorial valuation identity then gives k+k−k=k.

Consequently, modulo 2^(k+2), every nonempty proper subset disappears after multiplication by its factor 2(−2)^|subset|. The full subset contributes exactly 2^(k+1) times the Boolean AND of the k marks, up to sign (irrelevant at that modulus). The flat term is fixed. No bounded order of frozen interaction measurements can replace the precision-dependent ledger. The deciding bit needs k adaptive XOR queries in the worst case: the transcript at the all-ones assignment must isolate it, whereas fewer than k parity equations leave a positive-dimensional affine fiber. Reading all k marks attains the bound.

This is a hierarchy of *frozen comparison variables*, not a claim that actual prime cones realize all 2^k assignments. The two concrete pairs only certify their stated finite aliases. Neither result bounds prime gaps or long runs in the difference triangle.

## Replay

```js
const cases=[
 [[22549,22567,22571,22573,22613],null,[14,5,2,0],24],
 [[13757,13759,13763,13781,13789],null,[14,5,2,1],8],
 [[1112623,1112651,1112653,1112663,1112677,1112689],2,[14,2,2,0],-60],
 [[889391,889411,889429,889439,889453,889481],2,[14,2,2,1],20]
];
function prime(n){if(n<2)return false; for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function b(n,k){if(k<0||k>n)return 0; let c=1;for(let i=1;i<=k;i++)c=c*(n+1-i)/i;return c;}
for(const [p,mark,want,value] of cases){
 let seen=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))seen.push(n);
 if(seen.join()!=p.join())throw Error("consecutiveness");
 let y=p.slice(1).map((x,i)=>(x-p[i])/2),N=y.length-1,marks=[];
 const h=y.map((x,i)=>mark===null||i===mark?x:0);
 const w=h.map((x,i)=>(N-i)%2?-x:x);
 for(let d=0;d<N;d++){const z=y.slice(1).map((x,i)=>x-y[i]);if(z.includes(0))throw Error("tie");
 marks.unshift(z.map(Math.sign));y=z.map(Math.abs);}
 const finish=(a,j)=>w.reduce((v,x,i)=>v+x*b(N-a,i-j),0),A=[finish(0,0),0,0,0];
 function visit(r,a,j,v){if(r===3)return;for(let t=a+(r>0?1:0);t<N;t++)for(let u=0;u<=t;u++){
  if(marks[t][u]!==-1)continue;const z=v*b(t-a,u-j);
  A[r+1]+=z*finish(t,u);visit(r+1,t,u,z);
 }}
 visit(0,0,0,1);
 const residues=A.map((x,r)=>x&((16>>r)-1));
 if(residues.join()!=want.join())throw Error("ledger "+residues);
 let c=[1];for(const signs of marks){const z=Array(c.length+1).fill(0);for(let j=0;j<c.length;j++){
  z[j]-=c[j]*signs[j];z[j+1]+=c[j]*signs[j];
 }c=z;}
 const v=2*h.reduce((a,x,i)=>a+x*c[i],0);
 if(v!==value||(v&31)!==((2*A[0]-4*A[1]+8*A[2]-16*A[3])&31))throw Error("value");
}
for(const k of [0,2])if(cases[k][0].some((x,i)=>(x-cases[k+1][0][i])%8))throw Error("labels");
```
