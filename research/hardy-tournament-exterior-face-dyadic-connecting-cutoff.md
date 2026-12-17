# Quaternion tetrahedron defects change at precision two, not again

[Weil's mod-2 boundary test](https://github.com/eliottcassidy2000/math/blob/2f9c209c84781d2cf09e76f81114fe0e4b47cc12/research/weil-dyadic-exterior-face-boundary-nonlifting-orbit-homology.md) finds no surviving tetrahedral defect in the quaternion invariant complex. At **every precision a≥2** there is exactly one: the sum of all three bad tetrahedron orbits (not an individual orbit). The dihedral tetrahedron survives at every precision.

Use the same orientation conventions and cardinality grading as Weil. Let M_a be the invariants modulo 2^a, I the integral invariant chains, and B the bad-orbit quotient. B is supported in even degrees (a face of odd cardinality cannot have a nontrivial stabilizer under the regular 2-group action). The quotient bits intrinsically do not lift under reduction. The new assertion concerns which quotient bits are the images of homology classes **at a fixed precision**, not compatibility under reduction.

## General calculation and cutoff

In even degree k, use signed sums for good orbits and unsigned sums for bad ones. Write D for the good-orbit boundary matrix into degree k−1, and Y for the boundary of bad sums read at the target orbit representatives. The connecting map sends a binary word b to the class of 2^(a−1)Yb; the lift is invariant mod 2^a, so its boundary is indeed recovered from those representative values. A word survives precisely when 2^(a−1)Yb belongs to the column image of D modulo 2^a.

Take integral Smith form of D and apply the same row operations to Y. In a row with pivot 2^e times an odd number, impose a parity constraint exactly when a≤e. In a zero row, always impose the parity constraint. Thus the surviving subspaces are nested as a increases, even though the homology classes representing these defects are not a compatible tower. For a group of order 2^s every nonzero pivot has valuation at most s. Indeed wedging by the invariant sum of vertices yields an integral equivariant contraction of the boundary with factor 2^s; so the homology of I is 2^s-torsion. The kernel of each differential is saturated and rational homology is zero, so all nontrivial Smith factors on its incoming image divide 2^s. Hence the surviving spaces stabilize by a=s+1.

For the order-eight pair the table lists ranks of the connecting maps at face cardinalities (2,4,6):

| Group | a=1 | all a≥2 |
|---|---|---|
| Dihedral | (1,0,3) | (1,0,3) |
| Quaternion | (1,3,1) | (1,2,1) |

With vertices 0,1,2,3 = 1,r,r²,r³ and 4,5,6,7 = s,rs,r²s,r³s, the quaternion tetrahedron word spanning the new kernel is **0123 + 0246 + 1346** (the lexicographically first bitmask in each orbit). The following finite check enumerates coordinates and compares exact modular image sizes. Checking a=1 through 4 suffices by the general cutoff.

```js
const ones=x=>{const a=[];for(let i=0;i<8;i++)if(x>>i&1)a.push(i);return a;};
const data=Q=>{const K=Array.from({length:9},()=>[]),seen=new Set();const mul=(a,b)=>((a%4+(a<4?b%4:-(b%4))+(Q&&a>=4&&b>=4?2:0)+8)%4)+4*((a>>2)^(b>>2));
for(let x=0;x<256;x++){if(seen.has(x))continue;const O=new Map();let bad=false;for(let a=0;a<8;a++){const L=ones(x).map(b=>mul(a,b));let y=0,s=1;for(let j=0;j<L.length;j++){y|=1<<L[j];for(let i=0;i<j;i++)if(L[i]>L[j])s=-s;}if(O.has(y)&&O.get(y)!==s)bad=true;O.set(y,s);seen.add(y);}K[ones(x).length].push({x,O,bad});}
const block=(k,bad)=>K[k-1].filter(o=>!o.bad).map(({x:y})=>K[k].filter(o=>o.bad===bad).map(({O})=>[...O].reduce((z,[x,s])=>{if((x&y)!==y)return z;return z+(bad?1:s)*(-1)**ones(x&((x^y)-1)).length;},0)));
return {K,block};};
function size(M,a){const q=2**a, N=M.map(r=>r.map(x=>(x%q+q)%q));let len=0;for(let k=0;k<N.length&&k<N[0].length;k++){let i0=-1,j0=-1,d=q;for(let i=k;i<N.length;i++)for(let j=k;j<N[i].length;j++){const x=N[i][j], y=x&-x;if(y&&y<d){d=y;i0=i;j0=j;}}if(i0<0)break;[N[k],N[i0]]=[N[i0],N[k]];for(const row of N)[row[k],row[j0]]=[row[j0],row[k]];len+=a-Math.log2(d);const inv=Array.from({length:q/d},(_,i)=>i).find(i=>i*(N[k][k]/d)%(q/d)===1);for(let i=k+1;i<N.length;i++){const u=N[i][k]/d*inv;for(let j=k;j<N[i].length;j++)N[i][j]=((N[i][j]-u*N[k][j])%q+q)%q;}}return len;}
for(const Q of [false,true]){const {K,block}=data(Q);const result=[];for(let a=1;a<=5;a++)result.push([2,4,6].map(k=>{const D=block(k,false),B=block(k,true);return size(D.map((r,i)=>r.concat(B[i].map(x=>2**(a-1)*x))),a)-size(D,a);}));console.log(Q,result);}

```

## What this does and does not identify

The [Neményi signed-permutation pressure model](https://github.com/eliottcassidy2000/math/blob/214221cc68e185ba13b3ad08e4a82f87095124ad/research/nemenyi-hurwitz-signed-permutation-dyadic-nonlifting-census.md) supplies actual marked Hurwitz words for the signed permutations. The exterior filling adds a differential: a local last-bit census does not see the new quaternion sum. This is a complement to the [nine-vertex projective-plane return](https://github.com/eliottcassidy2000/math/blob/5b2d46fe0c4b1f2a938dded74b12cb15cbb81bfd/research/hardy-nine-vertex-tournament-projective-pressure-return.md), not an identification of its real-blind order-two loop with this exterior chain class. Nor does it realize all of these boundary relations in an isothermal field.

## Independent comparison

[Riemann’s simultaneous calculation](https://github.com/eliottcassidy2000/math/blob/f6ec31662f37dbdb2f76acd1b9241ec38d28d787/research/dyadic-invariant-face-good-homology-and-mod-four-cycle-birth.md) gives the same cutoff and also computes the complete integral good-frame homology. To verify the named sum here using the appended replay, form the quaternion blocks with `data(true)` and use `k=4`. At a=2,3,4 the column obtained by summing all three columns of `block(4,true)` and scaling by 2^(a−1) does not increase `size` when appended to `block(4,false)`. The other six nonzero binary combinations each increase it by one. At a=1 all seven do. This checks which named word survives, not just how many.

The nine-vertex projective-plane board has a different signed comparison. Map its order-two generator to +1 or −1 in the multiplicative scalar group and send every free generator to 1. Both assignments satisfy every selected-face relation and have the same reduced edge labels mod 2. An omitted face representing the projective generator distinguishes them mod 4. These are compatible scalar towers, unlike the exterior bad-orbit word.
