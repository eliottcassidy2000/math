# The global typed covariance bank is not rank-tight at five or six sites

The [typed Walsh determinant](https://github.com/eliottcassidy2000/each-problem/commit/b404c47525327c56d07c6a4e9f7b26e72d51cae0) gives Q(n) independent affine coordinates and a lower bound Q(n) on positive orientation-bank size for exact joint first and second moments. Physical typed values impose a stronger constraint already at five sites.

**Exact minima:** n=5 requires five boards (rank lower bound 3), n=6 requires seven boards (rank lower bound 4). The weights may be arbitrary positive real numbers. At n=5 exactly two minimal sets of typed values work; at n=6 exactly one works. Board choices within a typed fiber are of course not unique.

The five-site raw coordinates are (c3,c5); the six-site ones are (c3,c5,c33), where c33 counts unordered pairs of vertex-disjoint directed triangles. Rescaling as in the normalized typed basis does not change the moment requirements. For five sites take masks 2,8,12,40,41 in increasing lexicographic arc order (bit 1 means i→j for i<j), with weights 7/16,3/16,33/128,9/128,3/64. For six sites take masks 2,8,80,88,140,152,156 with weights 15/256,75/256,5/32,15/128,21/256,45/256,15/128 respectively. All weights sum to one.

## Exact minimality and general upper bounds

Enumerate the joint typed value vectors of all labeled boards: eight at n=5, 29 at n=6. Append 1 and every degree-two product to each vector. A minimal positive representation must have linearly independent augmented moment columns: if dependent, use a nonzero kernel vector to move weights until a coefficient vanishes, preserving nonnegativity and every target moment. (The constant row ensures the kernel vector has both signs.) Therefore it suffices to solve all independent supports of increasing size. The code below filters by modular elimination at 101, but only rejects when the selected columns are independent mod 101 and adding the exact target increases rank there. Otherwise rational elimination tests consistency and positivity, so the filter introduces no false rejection. It finds exactly the stated minima.

In general put d=Q(n). The exact target augmented first/second matrix is a convex combination of matrices φ(T)φ(T)^T with φ=(1,typed nonconstant coordinates), dimension d. Because the constant entry is fixed, eliminating affine dependence as above gives a positive exact bank of at most d(d+1)/2 actual orientations. This is a rational compiler given the enumeration, not an efficient asymptotic algorithm.

**Approximate global covariance does approach the rank tariff:** the rank-one theorem of [Batson, Spielman and Srivastava, Twice-Ramanujan Sparsifiers](https://arxiv.org/abs/0808.0163) applies to the actual board feature vectors whitened by the uniform augmented Gram matrix (or the orthonormal typed Walsh basis including the constant). Thus for every ε∈(0,1) there is a positive bank on at most ceil(d/ε²) actual orientations whose augmented Gram lies between (1−ε)²I and (1+ε)²I. Normalize its weights by its constant-coordinate entry. Every typed covariance quadratic form then approximates the original within factors ((1−ε)/(1+ε))² and its reciprocal: variance is the infimum over the additive constant of the corresponding augmented quadratic form, so the multiplicative inequalities pass to this infimum. The first moment errors in whitened coordinates are O(ε), from the off-diagonal block of the augmented Gram. This applies simultaneously to every affine typed linear combination, even with physical overlaps, but is not an exact moment design. Exact rank-tightness fails at the two smallest nontrivial cases above; the all-order exact optimum remains open.

## Exact replay
All operations for target and final support certification use exact rational arithmetic. The code enumerates masks, cycle packs, and all smaller candidate supports.
```js
function census(n){let U=1<<(n*(n-1)/2),C=[],P=[],E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);for(let s=1;s<1<<n;s++){let a=[];for(let i=0;i<n;i++)if(s>>i&1)a.push(i);if(a.length!==3&&a.length!==5)continue;let p=[a[0]];function rec(R){if(!R.length){let m=0,b=0;for(let i=0;i<p.length;i++){let x=p[i],y=p[(i+1)%p.length],k=E.findIndex(z=>z[0]===Math.min(x,y)&&z[1]===Math.max(x,y));m|=1<<k;if(x<y)b|=1<<k;}C.push([a.length,s,m,b]);return}for(let x of R){p.push(x);rec(R.filter(y=>y!==x));p.pop()}}rec(a.slice(1));}
let D=new Map();for(let w=0;w<U;w++){let c3=0,c5=0,c33=0,tri=[];for(const [l,s,m,b] of C)if((w&m)===b){if(l===3){for(const t of tri)if(!(t&s))c33++;tri.push(s);c3++;}else c5++}
let a=n===5?[c3,c5]:[c3,c5,c33],k=a.join();D.set(k,(D.get(k)||0)+1)}
return [...D].map(([k,c])=>[k.split(",").map(Number),c])}
function mon(x){let a=[1,...x];for(let i=0;i<x.length;i++)for(let j=i;j<x.length;j++)a.push(x[i]*x[j]);return a}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function f(a,b=1n){if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
function sub([a,b],[c,d]){return f(a*d-b*c,b*d)}
function mul([a,b],[c,d]){return f(a*c,b*d)}
function div([a,b],[c,d]){return f(a*d,b*c)}
function solve(V,b){let n=V.length,m=b.length,A=Array.from({length:m},(_,i)=>[...V.map(v=>f(BigInt(v[i]))),f(b[i])]);let r=0,ix=[];
for(let j=0;j<n;j++){let k=r;while(k<m&&!A[k][j][0])k++;if(k===m)return null;[A[k],A[r]]=[A[r],A[k]];let z=A[r][j];for(let i=j;i<=n;i++)A[r][i]=div(A[r][i],z);
for(k=0;k<m;k++)if(k!==r&&A[k][j][0]){let s=A[k][j];for(let i=j;i<=n;i++)A[k][i]=sub(A[k][i],mul(s,A[r][i]));}r++}
for(let j=r;j<m;j++)if(A[j][n][0])return null;
let x=A.slice(0,n).map(a=>a[n]);return x.every(z=>z[0]>0n)?x:null;
}
function can(V,b){const p=101,m=b.length,n=V.length,A=Array.from({length:m},(_,i)=>[...V.map(v=>v[i]%p),Number(b[i]%101n)]);let r=0;for(let j=0;j<n;j++){let i=r;while(i<m&&!A[i][j])i++;if(i===m)return true;[A[i],A[r]]=[A[r],A[i]];let x=A[r][j],u=1;for(let t=p-2;t;t>>=1,x=x*x%p)if(t&1)u=u*x%p;for(i=r+1;i<m;i++){let z=A[i][j]*u%p;if(z)for(let k=j;k<=n;k++)A[i][k]=(A[i][k]-z*A[r][k])%p;}r++;}for(let j=r;j<m;j++)if(A[j][n])return false;return true}
function check(data){let V=data.map(([x,c])=>mon(x)),b=V[0].map((_,i)=>V.reduce((s,v,j)=>s+BigInt(v[i]*data[j][1]),0n)),total=b[0],best=[];
for(let k=1;k<=7;k++){let C=[];function go(s,l){if(s.length===k){let vv=s.map(i=>V[i]);if(!can(vv,b))return;let a=solve(vv,b);if(a)C.push([s,a.map(z=>f(z[0],z[1]*total).map(String))]);return;}for(let i=l;i<=V.length-(k-s.length);i++)go(s.concat(i),i+1)}go([],0);if(C.length)return [k,C.length,C.slice(0,5),b.map(String)]}
return null}
for(const [n,want] of [[5,[5,2]],[6,[7,1]]]){
 const R=check(census(n));
 if(!R||R[0]!==want[0]||R[1]!==want[1])throw Error('minimum');
}
```

Archive links: [typed Walsh rank and discriminant](https://github.com/eliottcassidy2000/each-problem/commit/b404c47525327c56d07c6a4e9f7b26e72d51cae0) supplies the exact rank; [star code moment blindness](https://github.com/eliottcassidy2000/math/blob/8ad3cbafb850cbc6ce17a9df95f51094140f4d06/research/ramanujan-tournament-star-code-sharp-Hamilton-moment-blindness.md) is a local conditional register; [physical typed lattice](https://github.com/eliottcassidy2000/each-problem/commit/faaf7a23580eaa655ad0f762b7505107c52a1293) shows why integral realizations matter. The next exact question is whether the excess over d is unbounded as n grows (rather than whether a linear weighted approximate bank exists). No Hamilton-spectrum conjecture follows.
