# Exact two-slab aperture for frozen Newton repair

The [previous modular switch bank](https://github.com/eliottcassidy2000/math/blob/c9aae4a21587b106f7cbabd01caa69bbf462d3d6/research/gilbreath-octic-million-width-exact-first-moment-joint-modular-repair.md) preserves the two lowest Newton moments inside each switch. Allowing those low changes to cancel across the two slabs instead gives a strictly larger repair. Here is an exact distinct-slot test before adding any reserve slots. It is a test of the frozen repair model, not a new witness for the four-hole chart or a statement about consecutive primes.

## Model and sharp budgets

For degree d, take two windows of L = 2^(d-1) sites each, starting at 0 and D ≥ L. On each site use a signed change in {-1,0,1}, so positive and negative changes are always disjoint physical site sets. Preserve the count separately in each window and preserve the total Newton moments of orders 1 through d−1. Measure the largest possible increase in the order-d moment (not a claim that every smaller increase is attained). This is the diameter over pairs of admissible 0/1 selections with the same two quotas and same low moments, maximizing over those quotas and moments. It need not be attainable from a particular pre-existing selection.

- Degree two: the sharp maximum is D, vs 2 for a contiguous bank of four sites.
- Degree three: the sharp maximum is 2D, vs 8 for a contiguous bank of eight sites.
- Degree four: contiguous 16 sites give 144, and the split with just one skipped site (D=9) gives 168. The largest exceptional separation is D=28, where the maximum is 1,800. For every D ≥ 29 the exact maximum is 8D. Below 29 the exceptions to 8D are (D, maximum): (8,144), (9,168), (10,168), (11,240), (12,264), (13,360), (14,240), (16,420), (17,420), (18,534), (20,690), (22,900), (28,1800).

The contiguous bounds above hold even *without* fixing the two half-quotas. Fixing them does not lower any of the three maxima. Example at D=28: remove {3,4,5,30,31,32}, insert {0,6,7,28,29,35}. The quotas are three and three; all lower total moments agree. This has no overlaps or fractional sites. If the fourth moment were repaired in each window while preserving every lower moment locally, each eight-site window would contribute zero (the signed local table below gives zero at the all-zero lower key). If just the first two lower moments are preserved locally, the transported third moment instead gives only 8D. At D=28 the larger result needs lower-order compensation between windows.

## Exhaustive finite table and infinite cutoff

Write a_k, b_k for local binomial moments of the signed changes, both in coordinates 0,…,L−1. Translating the right slab sends b_k to sum_i binom(D,k−i)b_i. For each local key of moments 1,…,d−1 keep the maximum at degree d; this is enough, because the matching key for the left side depends only on the lower right moments, and either local maximizer can be used independently. The replay enumerates at most 3^8 signed patterns per window. A signed pattern is itself a valid distinct-slot witness by taking its two supports, so no rounding is implicit.

For d=2 the local first moments are −1,0,1 and the local second moment is zero. For d=3 the local bounds at degrees 1,2,3 are 4,4,1 in absolute value. When D≥9, total cancellation at degree 2 forces b_1=0. The local table at b_1=0 has |b_2|≤2, and at b_2=2, a_2=−2 the two local order-three contributions cancel exactly. Smaller slopes give at most D+2. For d=4, |a_2|,|b_2|≤48 and |a_3|,|b_3|≤68. When D≥137, degree-two cancellation first forces b_1=0, then degree-three cancellation forces b_2=0. With the first two local moments zero the largest third moment is 8, and the two opposing extreme local fourth moments cancel. All smaller integer slopes give at most 7D+112<8D. This leaves the finite ranges verified below. The long-separation linear portion is also exhibited by the Thue–Morse polynomial (X^D−1) times the product of (1−X^(2^i)) for i=0,…,d−2, up to sign. It vanishes to order d at 1 and has order-d coefficient of magnitude D·2^((d−1)(d−2)/2).

## Replay (JavaScript)

```js
function curve(L,d){
let C=(j,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(j-i+1)/i;return a};
let M=new Map(), T=Array.from({length:L},(_,j)=>Array.from({length:d+1},(_,k)=>C(j,k)));
function rec(j,a){if(j===L){if(a[0])return;const key=a.slice(1,d).join(',');const old=M.get(key);if(!old||a[d]>old[d])M.set(key,a);return}for(let s=-1;s<=1;s++)rec(j+1,a.map((x,k)=>x+s*T[j][k]));}
rec(0,Array(d+1).fill(0));let B=Array.from({length:d+1},(_,k)=>Math.max(...[...M.values()].map(a=>a[k])));B[d]=Math.max(...[...M.values()].map(a=>a[d]));
const max=D=>{let z=0;for(const b of M.values()){const r=b.map((_,k)=>b.slice(0,k+1).reduce((x,v,i)=>x+C(D,k-i)*v,0));const a=M.get(r.slice(1,d).map(x=>-x).join(','));if(a)z=Math.max(z,a[d]+r[d]);}return z};
return {B,max,M}}
const expected = new Map([[8,144],[9,168],[10,168],[11,240],[12,264],
 [13,360],[14,240],[16,420],[17,420],[18,534],[20,690],[22,900],[28,1800]]);
for(let d=2;d<=4;d++){
 const L=1<<(d-1), {max,M,B}=curve(L,d),
 slope=[0,0,1,2,8][d], cutoff=[0,0,3,9,137][d];
 for(let D=L;D<cutoff;D++){
   const want=d===4?(expected.get(D)??slope*D):slope*D;
   if(max(D)!==want)throw [d,D,max(D),want];
 }
 const low=[...Array(d-2).fill(0),slope].join(',');
 const opposite=[...Array(d-2).fill(0),-slope].join(',');
 if(M.get(low)[d]+M.get(opposite)[d]!==0)throw "intercept";
 if(Math.max(...[...M.values()].filter(a=>a.slice(1,d-1).every(v=>v===0))
    .map(a=>a[d-1]))!==slope)throw "slope";
 if(JSON.stringify(B)!==JSON.stringify([null,null,[0,1,0],[0,4,4,1],[0,16,48,68,56]][d]))throw "bound";
}
for(let d=2;d<=4;d++){
 // Independent contiguous check without either half-quota.
 const C=(j,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(j-i+1)/i;return a};
 const T=Array.from({length:1<<d},(_,j)=>Array.from({length:d+1},(_,k)=>C(j,k)));
 const seen=new Map();
 for(let s=0;s<1<<T.length;s++){
   const v=T.reduce((a,t,j)=>(s>>j&1)?a.map((x,k)=>x+t[k]):a,Array(d+1).fill(0));
   const key=v.slice(0,d).join(',');
   const [lo,hi]=seen.get(key)??[v[d],v[d]];
   seen.set(key,[Math.min(lo,v[d]),Math.max(hi,v[d])]);
 }
 if([...seen.values()].reduce((z,[a,b])=>Math.max(z,b-a),0)!==[0,0,2,8,144][d])
   throw "contiguous";
}
console.log("all apertures checked");
```

The next chart-specific test is to find two uncommitted windows where the current selected/unselected pattern supports a switch from the joint table, not just where the unconstrained aperture is wide. Its sign, actual moment and compatibility with simultaneous repairs still need to be checked.
