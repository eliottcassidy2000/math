# Residue tolls for the Gilbreath leading wall

Follow the orange staircase in the supplied picture by measuring its **possible contribution to the wall**, instead of counting orange cells. This is a congruence refinement of [Euclid's charged path bound](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md), with a different sensor menu. It uses the old [signed modular first-crossing register](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) and [named comparison bounds](https://github.com/eliottcassidy2000/math/blob/d5951ba545f97f80679d75f18ad4e2da452723de/research/hadamard-bsd-common-kernel-jet-stability-stack-test.md): a candidate path must keep its own residues, not an independently best residue at each row.

Write h_i=(p_(i+3)−p_(i+2))/2 with p_1=2, and A_t(i)=D^t h_i for D the absolute forward difference. Original row t+1 has its second entry 2A_t(0). Thus if the leading entry has stayed 1, the next one stays 1 iff A_t(0)≤1. The original first difference starts with 1, so bounds on this half-gap wall prove all the corresponding leading values by induction.

## Modular toll recurrence

For each cell know its residue r mod a chosen m, and a lower bound l given by the least nonnegative representative (or the exact top value). If its left and right parents have upper bounds U,V and lower bounds L,R, a safe upper bound for the cell is the largest integer congruent to r mod m at most max(U−R,V−L). This follows by splitting on the actual larger parent. It is the maximum of the two rounded branch caps, so the bound has an exact backward best-path interpretation **in this relaxation**, not in the actual triangle with shared parents.

If every modulus on a portion of the panel is the same m and U_parent=mQ_parent+r_parent, in quotient units each directed step pays exactly

    ceil((r_sibling+r_child−r_parent)/m).

This is a nonnegative integer, even if the chosen parent was not the larger one. For m=2, parent parity XOR sibling parity gives child parity, so in original units the toll is precisely the parity flip on the traversed edge. At higher m a path also pays for the congruence of its direction at the subtraction, not just the sibling's smallest value. The needed mod-2 colors everywhere come from Rule 90/Pascal; higher colors are supplied only at named cells. No higher color at i=0 is used below.

## Two exact finite tests

* With just parity and the exact first 58 half-gaps, the first unresolved wall value is depth 57: its cap is 2, while the actual value is 0. A single extra bit, reading one off-wall cell modulo 4 instead of modulo 2, closes it. There are exactly **52** such cells in that cone. The earliest is (depth 5, column 30), of value 2; it is the **only orange** one among the 52. Each of the other 51 is of value 1: their extra bit helps by cutting a route's upper bound, not by charging more to the orange sibling. This is an exact result for the stated relaxation and menu, not a claim that the data are logically necessary for verifying a numerically known triangle.
* On the first 2,048 half-gaps, ending at prime 17,891, provide off-wall colors mod 8 up to depth 25. Above that layer, continue the bound using just parity. This certifies all 2,047 later half-gap wall cells along with the known top one. In this **whole-depth-strip menu** 25 is the least successful depth: 24 leaves 67 unresolved wall cells, first at depth 1769. Refining a modulus from 2 to 8 can only decrease the upper bound and increase usable lower bounds, so checking 24 settles all thinner strips. Parity alone leaves 1,980 unresolved cells. These are named residue inputs, not an unconditional infinite barrier.

For the strengthened problem, a proof of the base conjecture would follow from a uniform statement forcing every potential wall path to exhaust its residue toll budget, or from supplying provable off-wall congruence restrictions that make this bound ≤1 at each depth. Neither the orange cover nor a finite color replay proves that statement. [Gauss's shared-middle two-row bound](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) offers a complementary improvement that keeps correlations dropped by this relaxation.

## Replay

The true triangle below supplies *only* the declared finite off-wall residue measurements. The verifier computes all parity itself and never reads wall magnitudes. Geometry and data are therefore separate. Depth/column coordinates are in the normalized half-gap array, zero based.

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function primes(N){const c=new Uint8Array(N+1), p=[];for(let i=2;i<=N;i++)if(!c[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)c[j]=1;}return p;}
const p=primes(20000),N=2048,h=p.slice(2,N+2).map((v,i)=>(v-p[i+1])/2);
const v=[h];for(let t=1;t<N;t++)v.push(D(v[t-1]));
const mod=(x,m)=>(x%m+m)%m;
function verify(N,mFor){
 let U=h.slice(0,N), par=U.map(x=>x&1), fail=[];
 for(let t=1;t<N;t++){
  const pn=D(par),Z=[];
  for(let i=0;i<U.length-1;i++){
   const low=j=>t===1?h[j]:mFor(t-1,j)===2?par[j]:mod(v[t-1][j],mFor(t-1,j));
   const a=Math.max(U[i]-low(i+1),U[i+1]-low(i)),m=mFor(t,i),
         r=m===2?pn[i]:mod(v[t][i],m);
   Z.push(a-mod(a-r,m));
  }
  U=Z;par=pn;if(U[0]>1)fail.push(t);
 }
 return fail;
}
const bad=verify(N,()=>2);if(bad[0]!==57||bad.length!==1980)throw Error("bad parity panel");
const strip=(T,m)=>(t,i)=>i>0&&t<=T?m:2;

const fails=verify(N,strip(24,8)), good=verify(N,strip(25,8));
if(fails.length!==67||fails[0]!==1769||good.length!==0||p[N+1]!==17891)throw Error("strip audit");
const hits=[];
for(let t=1;t<57;t++)for(let i=1;i<58-t;i++){
 if(!verify(58,(r,j)=>r===t&&j===i?4:2).length)hits.push([t,i,v[t][i]]);
}
if(hits.length!==52||hits[0].join()!=="5,30,2"||hits.filter(z=>z[2]>=2).length!==1)throw Error("single-bit audit");
console.log(hits);

```
