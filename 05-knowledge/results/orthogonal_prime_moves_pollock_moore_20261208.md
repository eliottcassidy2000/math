# Two prime controls and an exact lift: the triangle, the cubic, and Moore closure

This extends the [mixed and binary rail comparison at 19 and 37](prime_geometry_19_37_signed_rails_20261208.md). The distinction throughout is between a local response and an absolute height.

## 1. Two residue legs and an exact carry

For 19 and 37 the two Chinese remainder idempotents are literally consecutive in absolute value:

    e_19 = −37,  e_37 = 38,  e_19 + e_37 = 1,  e_19 e_37 = −1406.

As consecutive Euclid parameters 38 and 37 they give the primitive triple

    (38²−37², 2·38·37, 38²+37²) = (75,2812,2813).

The even leg is four times the joint modulus 703. Modulo the two primes the triple reads (−1,0,1) and (+1,0,1), respectively. In general the construction works for the coprime pair (p,2p−1), using 2p,2p−1 whether or not both moduli are prime. This is a genuine correspondence with the legs of the triangle, not a Euclidean interpretation of CRT itself: the orthogonality of e_19,e_37 is in the product ring.

### Physical tournament moves on a fixed spine

Let the core be the transitive order v_0,...,v_(n−1). Add one apex z and let b_i=1 when z beats v_i. Hold b_1=1. Mark the single arc between z and v_0. If it changes b_0=0 to b_0=1, the Hamiltonian-path gain is exactly

    gain = sum_(i≥2) 2^(i−1) (1−b_i).

Here is a proof, not just a bit analogy. Each Hamiltonian order has one or two increasing runs separated by z. Paths gained start at z followed by the whole core, or place z before a second run starting at v_0. For a first run ending at v_i the interior v_1,...,v_(i−1) may independently go to either run, giving 2^(i−1) choices if b_i=0. A path lost with v_0 immediately before z must start there. Its second run must start at v_1 and is unique because b_1=1. This cancels the gained start-at-z path. So an arbitrary nonnegative even gain 2d is realizable on a fixed-length scaffold by reading the binary complement of d in the apex contacts. To retain one Hamiltonian spine across every setting up to a fixed budget, freeze an extra high contact b_j=0 above all variable bits; the common path v_0,v_j,z,v_1,... (remaining core in order) avoids the test arc. This adds a known high power of two to every gain, which is subtracted from the readout or in differences of gains.

In particular there is a physical 3-stage exact gain selector. Given residues of d, program d_1=37a, 0≤a<19, to hit the mod-19 residue. Then program the canonical d_0 in [0,702] with both residues; that contact rewrite changes the gain by a multiple of 2·19. Finally program d=d_0+703q, changing the gain by exactly 1406q without changing either residue. Each stage uses only apex-to-core comparisons and the readout is always the same single test arc. No assumption of independent bits through a carry is needed. The theorem is for an exact **difference** H_after−H_before, not a prescribed H_before.

A different realization uses three genuinely independent single-arc switches on separate blocks of an ordered join:
- 325→843 gives ratio 13 mod 19 (order 18) and ratio 1 mod 37;
- 139→291 gives ratio 1 mod 19 and ratio 17 mod 37 (order 36);
- 713→2119 preserves both residues, with exact gain 1406 on its own block.
All six local counts are units modulo 19·37. Ordered join multiplies the counts, so the two screws have no residue cross-talk and the last one changes only the absolute height. Copies of the first two blocks give every pair of *nonzero* residue targets, with either setting of the last arc. The global lift of this particular multiplicative join is sparse; it does not prescribe an arbitrary absolute count.

## 2. The tournament's triangle is ternary in exactly two dimensions

Use the three cyclically ordered edge readings x=(x_01,x_12,x_20). Let B be the vertex-edge incidence matrix. The signed score differences are Bx, while circulation is c=x_01+x_12+x_20. The rank-two plane x_01+x_12+x_20=0 is perpendicular to the circulation axis. Since B^T B=3I−J,

    ||x||² = (||Bx||² + c²)/3.

This is the actual Pythagorean law on the first tournament face. Three comparisons yield two independent score differences and one independent closure. The projected coordinate directions of the three comparison slots have equal norm and mutual angle 120 degrees, giving the A2 picture. For tournament signs ±1, a cyclic triangle puts all its energy into circulation, while a transitive triangle splits it 8/3 versus 1/3. This is an orthogonal decomposition, not a claim that multiplication and addition alone literally define a Euclidean triangle.

## 3. The prime triangle rotates a Pollock patch

The hypotenuse is also 2813=29·97=53²+2²=38²+37². In fact

    (38,37) = (1/97) [[72,−65],[65,72]] (53,2),

so the transfer uses the Pythagorean triple (65,72,97). For any cubic or lower-degree f, the exact reflection formula is

    f(c+x)+f(c−x)=2f(c)+f''(c)x².

Hence the four indices c±53,c±2 and c±38,c±37 give equal totals simultaneously on all five Platonic figurate columns, for any integer c≥53. A fifth singleton can be kept. Making the centers different reveals the obstruction to a unit step: the resulting gain is exactly 1365[f''(c)−f''(d)], because 53²−38²=37²−2²=1365. For tetrahedrals this is 1365(c−d), not 1.

The escape is to compose two smaller square transfers with consecutive gains and cancel the common rows. Take the two equal-radius swaps
    (5,5)↔(1,7),    (5,12)↔(0,13).
Their first squared-coordinate changes have magnitudes 24 and 25. Give each reflected pair centers separated by one, translate one whole trade by one, and use opposite orientations. The three overlapping rows cancel. An explicit resulting distinct five-row unit trade, in normalized offsets, is

    (1,5,10,19,25)  →  (0,6,12,16,26).

Add the same nonnegative center to all offsets. The sums of the offsets and their squares agree, and the cube sum increases by exactly 6. Hence the five Platonic sequences give simultaneous gains **1,4,6,15,27** in tetrahedral, octahedral, cubic, icosahedral and dodecahedral order. This uses the leading coefficient of each polynomial, not the number of summands asserted by Pollock. A checkable derivation of the cancellation: use centers (0,1) for the 24-trade and (1,2) for the 25-trade; form L_24+R_25 minus R_24+L_25, where L_D uses the larger first offset. Cancel offsets −4,1,6 and translate by 11. The identity is exact, but its five-row starting heights lie on a sparse cubic rail.

## 4. What actually makes the 2→3 transition finite

The regular spherical-map condition is 1/p+1/q>1/2 for p-gonal faces and q faces at a vertex. Up to duality the spherical angle triples are (2,3,3),(2,3,4),(2,3,5); duality gives one self-dual solid and two pairs, for five. The previous exponent-budget triple (2,3,6) is the **flat equality boundary**, and (2,4,8) is on the negative-defect side since its reciprocals sum to 7/8. This explains the genuine geometric role of lengths 3 and 5, both Fermat primes; length 17 and every larger prime already fail the spherical inequality with angles 2 and 3. Thus an additional Fermat prime could produce more constructible polygons but no sixth Platonic solid. The real historical bridge is [Pollock's extension of Fermat's polygonal-number principle to higher finite differences](https://makingscience.royalsociety.org/items/ap_32_15/unpublished-paper-on-the-extension-of-the-principle-of-fermats-theorem-of-the-polygonal-numbers-to-the-higher-orders-of-series-whose-ultimate-differences-are-constant-with-a-new-theorem-proposed-applicable-to-all-the-orders-by-frederick-pollock).

On the Moore side, degree two has one nonbacktracking continuation and the odd polygons C_(2D+1) attain the bound for every diameter D. Once branching starts, [Damerell's theorem](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA) rules out diameter ≥3. At degree three and diameter two, root at a vertex. Its three branches each have two leaves; every pair of branches has a perfect matching between its leaves (two links from one leaf to a branch create a 4-cycle; each leaf must have two links). Relabel leaves so two matchings are identity. The third matching must be the transposition, since identity would create triangles. That single three-way closure forces the Petersen graph. Degree two leaves the period free; degree three has the first nontrivial closure permutation and its value is forced. This doesn't resolve the degree-57 existence question.

## Replay

```js
const check=b=>{if(!b)throw Error('failed')};
function board(d){
  let n=2+Math.max(1,d.toString(2).length);
  let b=Array.from({length:n},(_,i)=>i===0?0:i===1?1:1-((d>>(i-2))&1));
  function count(){
    let m=n+1,z=n,F=1<<m,A=Array.from({length:m},()=>[]);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i].push(j);
    for(let i=0;i<n;i++)(b[i]===1?A[z].push(i):A[i].push(z));
    let V=Array.from({length:F},()=>Array(m).fill(0));
    for(let i=0;i<m;i++)V[1<<i][i]=1;
    for(let s=1;s<F;s++)for(let i=0;i<m;i++)if(V[s][i])
      for(let j of A[i])if(!(s&(1<<j)))V[s|(1<<j)][j]+=V[s][i];
    return V[F-1].reduce((a,b)=>a+b,0);
  }
  let L=count();b[0]=1;return [L,count()];
}
for(let [d,L,R,p,ratio,ord] of [[259,325,843,19,13,18],[76,139,291,37,17,36],[703,713,2119]]){
  check(board(d).join()===[L,R].join()&&R-L===2*d);
  if(p){
    let q=56-p;check(R%q===L%q&&R%p===L*ratio%p);
    let x=1;for(let i=1;i<=ord;i++){x=x*ratio%p;check((x===1)===(i===ord));}
  }else check((R-L)%703===0);
}
let f=[1,5,10,19,25],g=[0,6,12,16,26];
check([1,2,3].map(k=>g.reduce((s,x)=>s+x**k,0)-f.reduce((s,x)=>s+x**k,0)).join()==="0,0,6");
let L=[-5,5,-4,6,1,1,-11,15],R=[-1,1,-6,8,-4,6,-10,14];
for(const s of [-4,1,6]){L.splice(L.indexOf(s),1);R.splice(R.indexOf(s),1);}
check(L.map(x=>x+11).sort((a,b)=>a-b).join()===g.join());
check(R.map(x=>x+11).sort((a,b)=>a-b).join()===f.join());
check(72*53-65*2===97*38 && 65*53+72*2===97*37);
check(75**2+2812**2===2813**2);
```
