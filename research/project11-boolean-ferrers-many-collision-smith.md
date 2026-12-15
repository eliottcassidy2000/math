# Multiple collisions in a Boolean Ferrers cap: a complete Smith spectrum

The [one-collision-axis factorization](https://github.com/eliottcassidy2000/math/blob/552e5230a1e853b44e4a3603e829d475e5b844e4/research/project11-ferrers-integral-two-node-smith.md) separates all noncolliding axes. Here every axis can collide and the actual puncturing matters. A symmetric chain *linear basis* gives the entire raw Hasse spectrum for one natural family; no Newton diagonal budget or independently chosen repairs are used.

Work over a DVR with residue characteristic zero or p>max(m,2). In m axes take the same ordered two-jet marks at 0 and δ with a=v(δ)>0. Choose both monomials and read indices in the downset of {0,1,2,3}^m in which at most k coordinates equal 3. This is the cutoff on the upper block of each axis, not a full tensor product unless k≥m.

For each b=0,…,m pick b collision coordinates and one of two unit indices for the others, giving multiplicity binom(m,b)2^(m−b). For each j=0,…,min(k,⌊b/2⌋) set
```
L = min(k,b−j)−j+1,
chain multiplicity = binom(b,j)−binom(b,j−1).
```
That chain contributes valuations a(2b−L+2i−1) for 1≤i≤L. Collect and sort all lists. Example: in the all-collision sector when m=2,k=1, the valuations are (3a,4a,5a), not (2a,4a,4a) obtained by truncating the independent axis Smith diagonals. Even their sum is different.

## The native comparison on the Boolean subset lattice

In the Newton basis 1,x,x²,x²(x−δ), Hasse values at 0 and δ are lower triangular. Eliminate the first two unit readings, leaving the collision block [[δ²,0],[2δ,δ²]]. All row operations used to separate that block lower the row index, so they preserve the actual downset. Thus the m-axis matrix splits into the stated sectors. In a b-axis sector, label the upper digit indices by subsets B of [b] with |B|≤k. Its row B and column A entry is zero unless A⊆B, and otherwise equals δ^(2b)(2/δ)^(|B∖A|).

Let U add an element to a subset, by summing all one-element extensions. Then the sector is δ^(2b) exp((2/δ)U), on the Boolean space truncated above rank k. Factorials are units because p>b. The coefficients of U^t are t! along the inclusion relation.

## Why the chains are integral here

Let D remove an element of a subset, summing all possibilities. For a primitive vector v of degree j in ker D,
```
D U^i v = i(b−2j−i+1) U^(i−1) v.
```
This follows from [D,U] acting by b−2j on degree j and induction. In each degree j≤⌊b/2⌋, the elements of chains from lower degrees map onto a basis of degree j−1 by D, with unit coefficients, so one can add a basis of the primitive kernel as a direct complement. Its rank is binom(b,j)−binom(b,j−1). Above the midpoint the chains from starts j≤b−degree are independent even after reduction: in a relation apply enough powers of D to isolate the smallest starting rank, with unit coefficient, and repeat. Their count matches the degree dimension, so they form an integral basis. The chain ends at degree b−j, since the next U-image is primitive and there is no kernel of D above the midpoint (its action on the displayed basis there is injective). Truncating above k now simply shortens each chain.

## Smith calculation on one chain

A chain of length L is an ordinary lower shift in its U-basis. For an s-minor the least exponent of δ is obtained using the last s rows and first s columns, giving a valuation floor a s(2b−L+s). The coefficient determinant of that corner, ignoring powers of 2, has entries 1/(i−j)! for row degrees i and column degrees j (zero when j>i). Multiply each row by i! to get the falling factorial polynomials (i)_j. Their Vandermonde on consecutive i is a unit for the same prime bound. Therefore the floor is reached. Consecutive differences of determinantal valuations are the displayed list.

The cutoff thus shortens actual chains before reading their integral Smith spectrum; it is not a choice of individually matched Smith values. This is a finite marked comparison in a supplied chart, not a construction of that chart in released Lean. The Boolean inclusion basis also explains why the independent-coordinate calculation mirrors Pascal/Rule 90 over characteristic two but cannot be transported there by this proof: the units used to split chains may cease to be units.

## Exact sector replay (20 shapes)
```js
const bin=(n,k)=>{if(k<0||k>n)return 0;if(k===0)return 1;return bin(n-1,k-1)+bin(n-1,k);};
const pop=n=>n?1+pop(n&(n-1)):0;
function expect(m,k){let a=[];for(let j=0;j<=Math.min(k,Math.floor(m/2));j++){const ell=Math.min(k,m-j)-j+1;for(let z=0;z<bin(m,j)-bin(m,j-1);z++)for(let i=1;i<=ell;i++)a.push(2*m-ell+2*i-1);}return a.sort((a,b)=>a-b);}
function smith(m,k){const L=Array.from({length:1<<m},(_,i)=>i).filter(n=>pop(n)<=k), K=3*m+2,p=11n,P=p**BigInt(K);const mod=x=>(x%P+P)%P;
const M=L.map(b=>L.map(a=>(b&a)===a?2n**BigInt(pop(b)-pop(a))*p**BigInt(2*m-pop(b)+pop(a)):0n));
const v=x=>{for(let j=0;j<K;j++){if(x%p)return j;x/=p;}return K;};
const inv=(x,P)=>{let a=x,b=P,u=1n,w=0n;while(b){const q=a/b;[a,b,u,w]=[b,a-q*b,w,u-q*w];}if(a!==1n)throw Error('unit');return u;};
let out=[];for(let i=0;i<L.length;i++){let b=i,c=i,nu=K;for(let j=i;j<L.length;j++)for(let t=i;t<L.length;t++){const z=v(M[j][t]);if(z<nu){b=j;c=t;nu=z;}}if(nu===K)throw Error('precision');[M[i],M[b]]=[M[b],M[i]];for(const row of M)[row[i],row[c]]=[row[c],row[i]];
const g=p**BigInt(nu), ui=inv(M[i][i]/g,P/g);for(let j=i+1;j<L.length;j++){const q=M[j][i]/g*ui%(P/g);for(let t=i;t<L.length;t++)M[j][t]=mod(M[j][t]-q*M[i][t]);}out.push(nu);}return out;}
let cases=0;for(let m=1;m<=5;m++)for(let k=0;k<=m;k++){let x=smith(m,k), y=expect(m,k);if(String(x)!==String(y))throw Error([m,k,x,y]);cases++;}console.log({cases});
```
