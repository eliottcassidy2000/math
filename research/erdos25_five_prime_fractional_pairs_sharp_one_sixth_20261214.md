# Sharp one-sixth diffuseness for pair guards on five-prime rows

**Proved.** For finite positive weights w, write s=Σw_i. If max w_i≤s/6, the product pair demands w_i w_j are a nonnegative combination of K₅ pair-incidence vectors. Consequently the least fractional pair-guard bill for all five-sets is e₂(w)/10. The cap 1/6 is sharp, including for reciprocal-prime weights. This is a finite certificate theorem, not an integral guard theorem or a solution of Erdős #25.

## Reduction to at most four fractional vertices

Use [Ramanujan's signed mass-shift reduction](https://github.com/eliottcassidy2000/math/commit/c3f8ac31751ea259fcd25417781af55aa54c681e) after rescaling to total weight 6 and cap 1. For any dual separator c with nonnegative sum on every five-set, minimize Σ c_ij w_iw_j, then minimize the number of unsaturated positive coordinates among minimizers. Free coordinates form a strict negative clique: transferring weight between two of them with c_ij≥0 is concave or affine and allows a move to the boundary. Thus at most four coordinates are free and there are h=3,4,5,6 unit weights, with light weights z_1,…,z_4∈[0,1] and S=6−h, padding with zeros. The h=6 case is uniform.

Let U=Σz_i². The total required mass of the five-sets is T=(36−h−U)/20. Its marginal at a light vertex i must be a_i=z_i(6−z_i)/4 and at a pair of lights b_ij=z_i z_j. A nonnegative distribution of mass T on light subsets with these marginals, followed by uniform heavy completions to size five, gives the full pair demands: light-to-heavy total at i is 4a_i−Σ_(j≠i)b_ij=h z_i, and the heavy-to-heavy totals follow by counting all ten pairs. Zero padding causes no artificial support since a zero vertex has marginal zero.

For h=5 choose only subsets of size at most two: pair-only mass b_ij, singleton mass a_i−Σ_j b_ij=z_i(2+3z_i)/4, and empty mass (11−6U)/20, all nonnegative as S=1 and U≤1.

For h=3, choose the omitted subset of the four lights, of size at most two. Write d_i=1−z_i, V=Σd_i², so Σd_i=1. The omitted pair-only, singleton-only and empty masses are, respectively,
```
(1−V)/20 + (d_i²+d_j²)/4 + d_i d_j;
3(1−V)/20 + 3d_i²/4;
3(1−V)/20.
```
They are nonnegative. The omitted marginals are T−a_i and T−a_i−a_j+b_ij, by summing those masses, giving exactly the required selected marginals after complementation. At most two lights are omitted, so all selected subsets can be completed.

## The four-unit shape has an exact dual certificate

Let h=4, lights x,y,z,u with sum 2, and average a separating price over all permutations of the four units. Denote its unit-unit, unit-light and light-light prices by A, B_i, C_ij. Each nonempty light subset L gives a five-set constraint
```
binom(5−|L|,2) A + (5−|L|) Σ_(i∈L) B_i + Σ_(i<j∈L) C_ij ≥ 0.
```
The objective is 6A+4Σ B_i z_i+Σ C_ij z_i z_j. The 15-row constraint matrix has rank 11: rows 1 through 10 and row 12, numbered by the binary light mask, have determinant −2560. Thus the cone is pointed. Every extreme ray has ten independent tight rows, whose signed maximal minors give its integer direction. The replay enumerates all 3003 ten-row choices, keeps exactly feasible directions, and gives 68 rays up to scaling, or the following 11 modulo permutations of the four lights. Columns are A; four B's; then pairs xy,xz,xu,yz,yu,zu.
```
0 0 0 0 0 0 0 0 0 0 1
0 0 0 0 1 0 0 -3 0 1 1
2 -3 -3 -3 -3 12 12 12 12 12 12
2 -3 -3 -3 2 12 12 -3 12 -3 -3
2 -3 -3 -3 12 12 12 -13 12 -13 -13
-2 3 3 3 3 -12 -12 -12 8 8 8
-2 3 3 3 3 -12 -12 8 8 -12 8
-2 3 3 3 3 -12 -12 28 8 -12 -12
0 0 0 0 1 0 0 1 4 -3 -3
2 -3 -3 2 2 12 -3 -3 -3 -3 2
3 -2 -2 -2 -2 3 3 3 3 3 3
```
All the objectives are nonnegative on the entire real capped light simplex, not just grid weights. Here are direct checks in the same order:
1. The sole term is zu. For ray 2 the expression is u(4−3x+y+z)≥0.
2. Ray 3 is 12(e₂−1)≥0 since Σz_i²≤Σz_i=2. With u fixed, e₂≥1+u−u², by concentrating the other three weights into (1,1−u,0). Ray 4 is ray 3 plus u(15u−10), hence at least 2u+3u². Ray 5 is ray 3 plus 10u+25u².
3. Rays 6–8 have constant-plus-linear part 12. Their negative pair terms each have coefficient −12 and lie in a bipartite graph, whose total weight is at most one since the total vertex weight is two. The remaining terms are nonnegative.
4. Ray 9 is u(4+x−3(y+z))+4yz. For t=y+z≤4/3 it is nonnegative. Otherwise use u≤2−t, yz≥t−1, and x≥0 to bound it by at least (2−t)(4−3t)+4(t−1)=1+3(t−1)².
5. Ray 10, with v=z+u, is −12+14v+3v²+12xy+2zu. If v≤1, use xy≥1−v to get ≥2v+3v², and if v≥1 the first three terms already give ≥5.
6. Ray 11 is 2+3e₂≥5.

Since every ray passes, the four-unit separator cannot be negative either. Combining all reduced shapes excludes every dual separator. The uniform fractional purchase 1/10 on each pair is feasible, and the positive K₅ decomposition saturates its dual with total e₂/10. Singletons cannot improve this when s≤1: replace a singleton by all pair extensions at no higher total cost. For reciprocals this is the finite pure packet regime used in the #25 hierarchy.

## Sharpness

For six distinct near-equal weights, a five-set omits exactly one vertex. Any pair demand would therefore be a constant minus the two corresponding omission masses. Opposite-pair sums would agree on any four vertices. The product demands violate that equality by a product of two nonzero differences. Six distinct primes in a fixed short proportional interval supply reciprocal examples with maximum fraction arbitrarily near 1/6 from above. This is also the r=2 case of [Hadamard's general upper barrier](https://github.com/eliottcassidy2000/math/commit/bc6bb5ca0b282af58510508fb434f2bc5c25f469).

## Exact ray replay (JavaScript, BigInt determinants)

```js
const pairs=Array.from({length:4},(_,i)=>Array.from({length:3-i},(_,j)=>[i,i+j+1])).flat();
const index=(i,j)=>pairs.findIndex(([a,b])=>a===i&&b===j);
const bits=n=>Array.from({length:4},(_,i)=>i).filter(i=>(n>>i)&1);
const mat=Array.from({length:15},(_,q)=>{const v=bits(q+1),h=5-v.length;return [h*(h-1)/2,...Array.from({length:4},(_,i)=>v.includes(i)?h:0),...pairs.map(([i,j])=>v.includes(i)&&v.includes(j)?1:0)]});
function det(a){let n=a.length,b=a.map(x=>x.map(BigInt));let s=1n,prev=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&!b[j][i])j++;if(j===n)return 0n;if(j!==i){[b[j],b[i]]=[b[i],b[j]];s=-s}const p=b[i][i];for(let k=i+1;k<n;k++)for(let l=i+1;l<n;l++)b[k][l]=(p*b[k][l]-b[k][i]*b[i][l])/prev;for(let k=i+1;k<n;k++)b[k][i]=0n;prev=p;}return s*b[n-1][n-1];}
function* comb(n,k,i=0,a=[]){if(k===0){yield a;return;}for(let j=i;j<=n-k;j++)yield* comb(n,k-1,j+1,a.concat(j));}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function* perms(xs){if(!xs.length){yield [];return;}for(let i=0;i<xs.length;i++)for(const q of perms(xs.filter((_,j)=>j!==i)))yield [xs[i],...q];}
const supports=[...perms([0,1,2,3])];
const raykeys=new Map();let count=0;const all=new Set();
for(const I of comb(15,10)){const rows=I.map(i=>mat[i]);const c=Array.from({length:11},(_,j)=>Number(det(rows.map(r=>r.filter((_,l)=>l!==j))))*(j%2?-1:1));if(!c.some(Boolean))continue;let g=c.reduce(gcd,0);let u=c.map(v=>v/g);const s=mat.map(row=>row.reduce((z,a,i)=>z+a*u[i],0));if(s.some(x=>x<0)&&s.some(x=>x>0))continue;if(s.some(x=>x<0))u=u.map(x=>-x);all.add(u.join(","));const other=supports.map(p=>[u[0],...p.map(i=>u[1+i]),...pairs.map(([i,j])=>u[5+index(Math.min(p[i],p[j]),Math.max(p[i],p[j]))])].join(",")).sort()[0];raykeys.set(other,other.split(",").map(Number));count++;}

console.log({count,orbits:raykeys.size,all:all.size,ray:[...raykeys.values()]});
```
