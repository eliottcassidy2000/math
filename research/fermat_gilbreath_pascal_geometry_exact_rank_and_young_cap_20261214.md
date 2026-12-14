# Shape is a real cost in the Rule 90 wall monitor

**Proved:** a geometrical rank rule for the Pascal lane readout, with a literal Gauss-circle specialization. **Exact on two actual consecutive-prime prefixes:** a disk/spheroid/box/simplex comparison, and an optimal plane Young mask. This bounds the next wall *under a specified next-gap cap*. It does not prove a uniform cap or Gilbreath.

## Archive inputs

- The [disk metagraph](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/gauss_disk_two_metagraphs_20261208/README.md) keeps the exposed frontier of a monotone grid, not only shell counts. Drop diagonal symmetry here: the observed prime lane weights need not be symmetric.
- The [cuboid/spheroid/simplex and re-marking session](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/fresh_remarking_quotient_and_divisor_arrangements_20261026.md) distinguishes the geometric carrier from the mark that survives gluing.
- The [perpendicular tournament staircase atlas](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/ramanujan_perpendicular_staircase_tournament_seam_matching_fibers_20261212.md) encodes a binary square by two fixed-spine tilings glued on a *named* diagonal. The marked [folded prime lanes](https://github.com/eliottcassidy2000/math/blob/2a132c93b23f8264d41bc6c18ca65ef9ed81f59d/research/gilbreath_right_edge_cap_lucas_folded_prime_sign_second_moment_20261214.md) supply the actual parity inputs. The [moving-band refinement](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) explains why the selected band must be *late* on the right edge.

## The new observation shape

Split a low binary address into d ordered coordinate blocks. For output u and input v, the binary square has entry 1 precisely when v is a bitwise submask of u. Complement the **row** address and the matrix becomes the no-carry matrix: u & v = 0. Its one-bit factor has entries [[1,1],[1,0]], so in a b-bit square it is a b-fold tensor product. This gives the same 3^b live positions as the single-impulse Rule 90 Sierpiński triangle after shearing Pascal's address (row,column) into (column,row−column). If encoding this square in tournaments, store its entries in the two named staircases, or use two named vertex banks. The off-diagonal entries of a binary square are not required to be complementary. Forgetting the bank labels or replacing the two tilings by one unmarked tournament loses the row and column that the theorem needs.

Take a coordinatewise lower ideal I of output addresses (a nonnegative disk, axis-aligned spheroid, simplex, cuboid, Young staircase, or intersection of any such masks). Let J be any set of still-variable input lanes, with the others fixed. Then
\[
\operatorname{rank}_{\mathbf F_2} Z_{I,J}=|I\cap J|.
\]
Indeed bitwise submask implies coordinatewise inequality, so all columns outside I are zero on I. On the common indices the principal submatrix is unit triangular in a linear extension of submask order. Thus this is also the exact number of independent XOR reads required for all named outputs in the unrestricted remaining-bit model: a depth-t adaptive parity tree has leaves of codimension at most t, and each successful leaf must lie in a fiber of the map. If each lane is XOR of m disjoint prime labels and none is supplied, the exact number of individual label reads is m|I| in that model; every supported label can change an output and therefore must be seen on every correct path. This is an observer cost, not an independence assertion about actual primes. The lower-ideal hypothesis is real: output I={1}, variable input J={0} gives rank one and intersection zero. Over F_p the same proof uses Lucas's base-p digit order and the Pascal matrix \binom{u}{v}, since the diagonal stays one and the support is the digitwise order.

For a quadrant disk of radius R inside the address square, let N(R) count all integer lattice points of the full disk. With all source lanes variable the code rank is exactly (N(R)+4 floor(R)+3)/4, by separating the origin, the axes and the strictly positive quadrant. Thus the rank discrepancy after subtracting quadrant area and the explicit axis term is exactly one quarter of the Gauss-circle discrepancy. This is an exact translation, not a new estimate for that discrepancy.

## Arithmetic Sierpiński numbers keep a different clock

The [78,557 arithmetic archive](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/research/sierpinski_78557_rule90_width36_clock_20261213.md) separates the Sierpiński triangle's binary no-carry rule from Selfridge's named divisibility channels. For example the 37 channel is n=27 mod 36. It cannot be recovered from n mod 2^s for any s: n=27 and n=27+2^s have identical input to that observer and different channel bits. The known period-36 certificate retains mod 9 alongside the binary phase. The signed-exponent argument in the [ternary register note](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/research/ramanujan_sierpinski_78557_signed_gate_rule90_ternary_register_20261213.md) proves every complete finite prime-cover period is divisible by 36 or 1068, so no purely dyadic period can prove this particular multiplier via such a bank. None of the shape matrices proves that 78,557 is the least multiplier.

## A next-gap test on actual consecutive-prime prefixes

Index primes p_0=2,p_1=3,… and let b_i=(p_i−1)/2 mod 2 for i≥1. At n=(H+1)L with L=2^b, use the last complete block of L even right-edge orders, k=HL+u, 0≤u<L. Its paid indicators are the low zeta transform of the lane values
\[
\ell(v)=\bigoplus_{q\subseteq H} b_{n-qL-v}.
\]
This is Lucas splitting on the *real* consecutive-prime tape, not on a replacement. A paid cell gives at least two integer height units in that block. A shape with w paid cells therefore provides 2w units later than every driver preceding the entire block. Each earlier driver is ≤ the historical gap maximum G (absolute differences never exceed the previous maximum). If 2w+2≥G and the exact late suffix check passes, every even trial gap ≤G produces wall 1, provided the old wall is 1. For the late check, scan the selected block from right to left using the true integer driver at that position and the number of paid cells strictly later (the replay uses the complete block for this separate late check). If there is a last strict reflection, the final even height is at most its driver minus the sum of all later drivers; without one it is at most gap minus total mass. Hence both routes leave an even height of 0 or 2, and the last comparison with the old wall 1 gives 1.

Both audited historical maxima are 72, so the target is 35 paid cells. The old wall is 1 and the largest late deficit using binary suffix mass is exactly 2 at both prefixes. Numbers below are **cells in the smallest passing member of each named shape family**; the two banks each have 16 raw prime labels per lane bit. Each shape was calibrated on the observed chart: these are not lower bounds for generic adaptive certification but exact read costs for subsequently recovering the full chosen output vector in the free-input model.

| Last exact prime | Shape | Threshold | Cells | Paid cells |
|---|---|---:|---:|---:|
| 38,891 | Disk x²+y² | 65 | 62 | 36 |
| 38,891 | Square max(x,y) | 7 | 64 | 37 |
| 38,891 | Simplex x+y | 10 | 66 | 39 |
| 38,891 | Ellipse 9x²+25y² | 1089 | 66 | 35 |
| 38,891 | Optimal Young staircase | — | **49** | **35** |
| 84,047 | Sphere x²+y²+z² | 18 | **69** | 35 |
| 84,047 | Spheroid x²+y²+4z² | 29 | 71 | 35 |
| 84,047 | Simplex x+y+z | 6 | 84 | 40 |
| 84,047 | Cube max(x,y,z) | 4 | 125 | 60 |

At 38,891 the optimal row lengths are (13,5,4,4,4,3,3,3,3,2,2,1,1,1,0,0). Minimize over decreasing row lengths by DP on (last length, paid count capped at 35). A new row of length l uses its known prefix payment and costs l cells. This proves the 49-cell optimum among all coordinate lower ideals on the 16×16 marked frame; the 49-cell 7×7 square itself buys only 29. The true next gaps are 12 and 6 respectively, each inside the certified cap. We do not have enough mass in some shape at every depth, nor an all-depth bound on the next prime.

## Replay

```js

function audit(n,L,side,dim) {
 const p=[],s=new Uint8Array(20*n);
 for(let x=2;p.length<n+2;x++)if(!s[x]){p.push(x);for(let t=x*x;t<s.length;t+=x)s[t]=1;}
 const H=n/L-1, b=p.map(x=>((x-1)>>1)&1), row=new Uint8Array(L);
 for(let v=0;v<L;v++)for(let q=H;;q=(q-1)&H){row[v]^=b[n-q*L-v];if(q===0)break;}
 for(let j=1;j<L;j*=2)for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];
 let A=p.slice(1,n+1).map((v,i)=>v-p[i]);const gaps=A.slice(),edge=[];
 while(A.length){edge.push(A.at(-1));A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));}
 for(let u=0;u<L;u++)if(row[u]!==((edge[H*L+u-1]/2)&1))throw Error("nonphysical");
 const G=Math.max(...gaps), goal=Math.ceil((G-2)/2);let tail=0,e=-Infinity;
 for(let i=edge.length-2;i>=H*L-1;i--){e=Math.max(e,edge[i]-tail);if(edge[i]&2)tail+=2;}
 if(e>2||edge.at(-1)!==1)throw Error("late check");
 const geom=dim===2?{
   disk:(x,y)=>x*x+y*y, simplex:(x,y)=>x+y, box:(x,y)=>Math.max(x,y), ellipse:(x,y)=>9*x*x+25*y*y
 }:{
   sphere:(x,y,z)=>x*x+y*y+z*z, simplex:(x,y,z)=>x+y+z,
   box:(x,y,z)=>Math.max(x,y,z), spheroid:(x,y,z)=>x*x+y*y+4*z*z
 };
 const families={};for(const [name,f] of Object.entries(geom)){
   let a=Array.from({length:L},(_,u)=>[f(u%side,Math.floor(u/side)%side,Math.floor(u/(side*side))),row[u]]).sort((a,b)=>a[0]-b[0]);
   let w=0,k=0;while(k<L){const t=a[k][0];while(k<L&&a[k][0]===t)w+=a[k++][1];if(w>=goal){families[name]=[t,k,w];break;}}
 }
 let best=null;
 if(dim===2){
  let dp=new Map([[side*1000,{c:0,shape:[]}]]);
  for(let y=0;y<side;y++){
    let pref=[0],next=new Map();for(let x=0;x<side;x++)pref.push(pref.at(-1)+row[x+side*y]);
    for(const [key,v] of dp)for(let len=0;len<=Math.floor(key/1000);len++){
      const k=len*1000+Math.min(goal,key%1000+pref[len]),c=v.c+len;
      if(!next.has(k)||next.get(k).c>c)next.set(k,{c,shape:[...v.shape,len]});
    }
    dp=next;
  }
  for(const [key,v] of dp)if(key%1000===goal&&(!best||v.c<best.c))best=v;
 }
 return {n,p:p[n],next:p[n+1],G,e,families,best};
}
const a=audit(4096,256,16,2), b=audit(8192,512,8,3);
if(a.p!==38891||b.p!==84047||a.best.c!==49||a.G!==72||b.G!==72||
 a.families.disk.join()!=="65,62,36"||b.families.sphere.join()!=="18,69,35")
 throw Error("fixture");
console.log(a,b);

```
