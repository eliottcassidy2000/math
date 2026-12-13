# Signed quadratic fiber caps: the 8,192-row additive seam is exact

**Unrestricted minima:** 4,096 rows: **1,046,528** (Fermat's prior exact result, also recovered below); 8,192 rows: **4,190,208**. Equality at 8,192 gives eight parallel affine ten-flats, with bad edges exactly within the flats. The first nonminimum is at least 1,046,890 at 4,096 and 4,190,926 at 8,192; these are lower bounds, not attainment claims.

Use the same marked covector board as [Euler's 2,048-row result](https://github.com/eliottcassidy2000/math/blob/4dedd6788c8f6cb16c7c88d690c83f231d8a3097/research/additive_seam_exact_2048_bad_partner_constraint_20261213.md). In the split polar space of dimension 2r, Q(x,z)=x·z, and a good pair has Q(difference)=1. The definitions of clean good/bad fibers and the half/convex recurrence are inherited. The new input is to count the points of the *required quadratic value*, not just the solutions to the linear equations.

## Signed common-neighbor count

Take a clean a-clique of bad fibers and anchor one representative at zero. Its partner is v≠0 with Q(v)=0. The other representatives x_i have Q(x_i)=1 and B(x_i,x_j)=1 for unequal indices. They all lie in v-perp, as do all common neighboring rows w, with B(w,x_i)=1 and Q(w)=1. The quotient v-perp/<v> is split of dimension 2r−2: extend v to a hyperbolic pair by choosing a vector paired to 1 and adding v to it if necessary to make its quadratic value zero. Removing that hyperbolic plane preserves the sign of the split Gauss sum. Each point of the quotient lifts to two rows and every common neighboring fiber contributes two rows, so the quotient point count bounds the fiber count, whether the partners project together or not.

If the projected x_i are dependent, the off-diagonal-one Gram matrix forces a even and their only possible nonzero relation uses all a−1 of them. The required pairings sum to 1 on this relation, so there are no neighbors. Otherwise take the first n of the x_i, where n=a−1 for odd a and n=a−2 for even a. Their span W is nonsingular. Its unique vector paired to 1 with each generator is their sum w0, of Q value n(n+1)/2. In their coordinates, the quadratic value at weight j is j(j+1)/2. The signed count on its orthogonal complement follows by Gauss sums.


The Gauss sign of j(j+1)/2 is s·(−1)^(n/2), for s=(+,+,−,−)[(n/2) mod 4], by the real minus imaginary parts of (1+i)^n. Since the whole quotient is split, W-perp has the same Gauss sign as W. Multiplying by (−1)^Q(w0) gives the effective sign s. If a is odd this gives the desired number of points with Q(w)=1 by ordinary splitting into the two quadratic values.

If a is even write R for the sum of all a−1 projected generators. It is in W-perp and the remaining equation is B(y,R)=1 for y in W-perp. If 4 divides a, Q(R)=0 and translation by R pairs the two Q values on this affine hyperplane. Otherwise Q(R)=1. In that case the restricted signed Gauss sum is the *full* signed Gauss sum on W-perp: inserting the half-space indicator gives (G−(−1)^Q(R)G)/2=G by shifting y by R in the weighted sum. These arguments give, for d=2r−a−1, the following cap on common neighboring fibers:
- 0 if d<0 (rank obstruction);
- 2^(d−1) if 4 divides a;
- (2^d−s·2^ceil(d/2))/2 otherwise.

The minus sign is because the good comparison requires Q=1. This is an ambient point count and only a cap for actual row addresses or fiber pairs.

## Recurrence and the last obstruction

In Euler's convex-clique recursion keep the good-fiber side unchanged, use the signed cap on the bad-fiber side, and start that side from the four-clique Turán deficit so that all sizes from five onward use the cap. With H the lower bound on any nonoptimal half, the no-optimal-half lower bounds before parity rounding are:

| rows | input H | lower bound |
|---:|---:|---:|
| 256 | 976 | 4,001 |
| 512 | 4,002 | 16,196 |
| 1,024 | 16,196 | 65,155 |
| 2,048 | 65,156 | 261,358 |
| 4,096 | 261,358 | 1,046,889 |

The inherited 128-row nonoptimal floor is Euler's. The [matched join and sharp optimal-half gap](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) have gap 6t with t equal to a half's fiber size; their arguments apply at these larger powers of two because the phase code is unchanged and t is even. In each row the optimal-half branch has no nonoptimal cost below the stated rounded bound. In particular no rectangle estimate is needed to recover the 4,096 optimum, and 1,046,890 now works as H for 8,192.

At 8,192, assume no optimal half and M≤4,190,924. The recurrence allows m_d only in [0,387] or [2896,3364]. At least one high direction exists because 387(q−1)<4H≤M. The [direction-code triangle inequality](https://github.com/eliottcassidy2000/math/blob/1165a46dcff0ec62325d4571e62e7ea401d821fa/research/additive_seam_1024_convex_fiber_caps_high_subspace_20261213.md) gives m_(d+e)≥m_d+m_e−(M−4H); hence the high directions and zero form a subspace U. Summing m_d and using M≥4H+2896 leaves |U|=512 or 1024. Apply [Fermat's rectangle cancellation and convex transverse degree bound](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md) verbatim: the exact margin after multiplying by |U|−1 is respectively 963,065 or 1,597,172,970, both positive. Thus any board at these costs has an optimal half. The matched join gives the lower bound 4,190,208 and equality description; the explicit three-bit pullback gives the upper bound. The sharp optimal-half gap is 3,072, larger than 4,190,924−4,190,208. Total parity rules out the next odd number. This supersedes the [coupled transverse bracket](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md); it does not assert that the same method closes all ranks.

## Exact replay

The degree inequality and projection into two direction bands are those of Fermat's proof. The closure check below uses the weaker sufficient 2l−q/2>s. All quantities in this replay are integers or exactly represented dyadic rationals; binomial products in the recursion are below 2^53.

```js

const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const jc=a=>{const d=2*r-a-1;if(d<0)return 0;if(a%4===0)return 2**(d-1);const n=a-1-(a%2===0?1:0);const sign=([1,1,-1,-1][(n/2)%4]);return (2**d-sign*2**Math.ceil(d/2))/2;};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}

function bands(r,H,B,f){
 const q=2**r,h=Math.min(q/2,B-4*H);
 const runs=[];for(let m=0;m<=h;m++)if(f(m)<=B){if(runs.at(-1)?.[1]===m-1)runs.at(-1)[1]=m;else runs.push([m,m]);}
 if(runs.length!==2||runs[0][0]!==0)return {runs};
 const s=runs[0][1],l=runs[1][0];if(2*l-q/2<=s||s*(q-1)>=4*H)return {runs,s,l};
 const sizes=[],out=[];
 for(let u=2;u<=q;u*=2){let b=u-1;if(h*b+s*(q-1-b)<4*H+l||l*b>B)continue;
 const N=q*(q/u-1),p=m=>2*m*(q-2*m)*(q-u)/(4*q);
 const P=Math.min(p(l),p(h)),L=Math.min(b*l+p(l),b*h+p(h)),D=2*Math.ceil(P),k=N?Math.floor(D/N):0;
 const S=N?k*(D-N*(k+1)/2):0;
 sizes.push([u,(L-B)*b+S]);}
 return {runs,sizes};
}
const cases=[[8,976,4001],[9,4002,16196],[10,16196,65155],[11,65156,261358],[12,261358,1046889]];
for(const [r,H,L] of cases)if(floor(r,H)!==L)throw Error("floor "+r);
const r=13,H=1046890,B=4190924,f=model(r).f;
const res=bands(r,H,B,f);
if(JSON.stringify(res)!==JSON.stringify({runs:[[0,387],[2896,3364]],sizes:[[512,963065],[1024,1597172970]]}))throw Error(JSON.stringify(res));
const z=[0,1,3,6,7,4,5,2],p=x=>x?(1^p(x&(x-1))):0;
for(let x=0;x<8;x++)for(let y=0;y<x;y++)if(p((x^y)&(z[x]^z[y]))!==1)throw Error("upper witness");
console.log({cases,at8192:res});

```
