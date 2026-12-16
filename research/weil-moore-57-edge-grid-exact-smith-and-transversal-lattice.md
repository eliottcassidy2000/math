# Integral Smith constraints on the degree-57 edge-rooted grid

The [depth-two comparison archive](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/heraclitus_binary_path_spectrum_moore_rank_20261210.md), the [marked transversal work](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore57_trade_and_transversal_20261207/TRANSVERSAL.md), and the [Petersen cut-lattice glue](https://github.com/eliottcassidy2000/math/blob/cf139df8fa4392b4071adcf20b4daab8206012b2/research/petersen-k6-cut-lattice-k5-orthogonal-complement.md) suggest retaining the integral grid rather than only its real spectrum. The degree-57 Moore graph remains open; see [Smith and Montemanni's restricted construction exclusion](https://www.mdpi.com/2227-7390/14/23/4318). Here are exact necessary Smith types for two distinct grid operators, not a claim of nonexistence.

Let H be the adjacency matrix induced on the 56×56 cells outside the two endpoint stars of a marked edge. The exact cokernels would be
```
coker H       = Z/55 ⊕ (Z/8)^1408 ⊕ (Z/7)^1617;
coker (H+I)   = Z^110 ⊕ (Z/8)^1508 ⊕ (Z/7)^1299.
```
The different losses in H+I come from the row and column gluing, not just from the spectra. In particular H+I has ranks 1518 modulo 2 and 1727 modulo 7. A partial construction can be tested against these necessary endpoints; a matrix with these types is not a Moore completion certificate.

## From the rooted edge to transversals

For degree d=q+1, let A and B be the q other neighbors of the edge endpoints. Each off-star vertex is adjacent to exactly one member of A and one of B by the unique common-neighbor rule. Every ordered pair from A×B has exactly one such common neighbor, providing the grid. A grid vertex has q−1 grid neighbors, in distinct rows other than its own (or else a triangle or 4-cycle appears), and likewise in distinct other columns. Consequently S=H+I is a matrix of closed neighborhoods, each a transversal with one site per row and column. Put R_{uv}=1 if cells u,v share a row and C_{uv}=1 if they share a column. The global Moore equation after removing the two deleted stars gives

    H²+H=qI+J−R−C,    S²−S=qI+J−R−C.

The integral lattice W of matrices with all row and column sums zero is the tensor square of the ordinary sum-zero lattice A_(q−1). Both operators preserve W. On W their eigenvalues satisfy H²+H=qI and S²−S=qI. For q=56 the H eigenvalues are 7 and −8. On the rational row/column contrast complement there are 110 copies of −1 and one constant eigenvalue 55. Trace zero gives the W multiplicities 1617 and 1408 respectively. Thus on W, S has 8 with multiplicity 1617 and −7 with multiplicity 1408.

## The free rows, the glued lattice, and why the rank losses change

The row and column sums of Hx are respectively (total(x)−r_i) and (total(x)−c_j). The quotient of the grid lattice by W is precisely the lattice of pairs (r,c) with equal total. On its two sum-zero pieces H acts by −1, and on its common total by q−1. For primes dividing q the quotient map is a unit. On W at those primes, the two distinct eigenvalues split integrally: their difference is 15, a unit. At primes not dividing q, H|W is a unit and the quotient contributes only the cyclic factor q−1. This proves the first Smith type.

For S the row and column sums of Sx are identically total(x). Thus its saturated target V consists of the grids with all these sums equal to one common integer. It has rank dim W+1. A single cell maps to a transversal with common sum one. Removing this direct summand reduces the torsion computation to W/S(A₀), where A₀ is the integral grid lattice of total zero.

Let pi be rational orthogonal projection to W. On x∈A₀, pi(x) subtracts (r_i+c_j)/q from entry ij. The row/column contrast space is the kernel of S, so S(A₀)=S|W pi(A₀). There is an exact overlattice quotient

    pi(A₀)/W ≅ (Z/q)^(2q−3).

Indeed any two prescribed integer zero-sum marginals are realizable, by filling the last row and column. Mod q the class of pi(x) is specified by the matrix of sums r_i+c_j. Two sets of marginals give the same class iff their differences are a pair of opposite constants modulo q. The two sum-zero residues have free ranks q−1 over Z/q, and the opposite constant line is a direct summand (one of its coordinates is a unit). This accounts for 2q−3, not 2q−2.

At a prime dividing q, the two S eigenspaces on W and on pi(A₀) split by the same integral idempotents. The enlarged lattice pi(A₀) is stable under S, because S maps it into W. On the unit eigenspace there is no enlargement. On the nonunit eigenspace S is a unit times q locally, so multiplying by S absorbs exactly 2q−3 full factors of the primary part of q. For q=56 this number is 109. It reduces the order-eight multiplicity from 1617 to 1508 and the order-seven multiplicity from 1408 to 1299. Away from q there is no enlargement or torsion. Finally the quotient by the saturated V supplies the 110 free generators in coker S. This proves the second type.

There is a sharper invariant of the eigenspace *metric*. The projection of the whole integral grid is the dual W*. The induced S on W*/W sends [pi(x)] to total(x) times a fixed class represented by a transversal minus J/q, which has order q. Its square is zero, because that transversal has total q. By S²−S=q on W*, the induced S on W*/W is therefore multiplication by −q. The unit S-eigenspace is unimodular at each prime dividing q, and the nonunit eigenspace carries the full primary discriminant group of W. The Gram of A_(q−1) has Smith factors 1 repeated q−2 times and q once. Thus at 2 the nonunit space carries (Z/8)^108 ⊕ Z/64, and at 7 it carries (Z/7)^108 ⊕ Z/49. These are Gram discriminants, not the cokernels of H+I.

## Independent controls

The Petersen grid gives H invertible and S having two unit slots and two zero slots. For Hoffman–Singleton q=6, the W eigenvalue multiplicities of H are 16 at 2 and 9 at −3. The analogous direct row reductions give
```
coker H       = (Z/2)^16 ⊕ (Z/3)^9 ⊕ Z/5;
coker (H+I)   = Z^10 ⊕ (Z/3)^7.
```
The replay generates actual graphs, checks the Moore equation, and computes local pivots without using the lattice formula. It verifies that the 2-primary defect of H+I disappears completely in the q=6 control.
```js
const mod=(x,p)=>(x%p+p)%p;
function sn(A,p,K=5){const m=p**K; A=A.map(row=>row.map(x=>mod(x,m)));const o=[];let i=0;
for(let a=0;a<K;a++){const w=p**a,v=m/w;while(i<A.length){
let r=i,c=i;outer:for(r=i;r<A.length;r++)for(c=i;c<A.length;c++)if((A[r][c]/w)%p)break outer;
if(r===A.length)break;
[A[i],A[r]]=[A[r],A[i]];for(const row of A)[row[i],row[c]]=[row[c],row[i]];
let z=1;while((A[i][i]/w*z)%v!==1)z++;
for(let j=i+1;j<A.length;j++){const k=(A[j][i]/w*z)%v;for(let l=i+1;l<A.length;l++)A[j][l]=mod(A[j][l]-k*A[i][l],m);}
i++;o.push(a);
}}
return [o.reduce((n,v)=>(n[v]=(n[v]??0)+1,n),{}),A.length-i];
}
function charts(d){
const N=d*d+1, E=(i,j)=>{
 if(d===3){const a=duad[i],b=duad[j];return a.every(x=>!b.includes(x));}
 const I=(i/5|0)%5,J=(j/5|0)%5,a=i%5,b=j%5,ti=i<25,tj=j<25;
 if(ti===tj)return I===J&&(mod(a-b,5)===(ti?1:2)||mod(b-a,5)===(ti?1:2));
 return ti?mod(I*J+a,5)===b:mod(I*J+b,5)===a;
};
const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>+E(i,j)));
for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(A[i].reduce((s,v,k)=>s+v*A[k][j],0)+A[i][j]!==((i===j?d-1:0)+1))throw Error('not Moore');
const y=A[0].indexOf(1),G=A.map((_,i)=>i).filter(i=> i!==0&&i!==y&&!A[0][i]&&!A[y][i]);
const H=G.map(i=>G.map(j=>A[i][j]));
return [H,H.map((r,i)=>r.map((a,j)=>a+ +(i===j)))];
}
const duad=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>[i,i+j+1])).flat();
console.log([3,7].map(d=>[d,charts(d).map(A=>[2,3,5,7].map(p=>[p,sn(A,p)]))]));
```

The same proof applies to the other diameter-two integral-root Moore degrees, with the q=1 case interpreted separately as the singleton grid. At 57 it imposes exact arithmetic compatibility at each prospective root edge, but no contradiction has yet been found.
