# Exact asymptotic for the two-reversal tournament count spectrum

Let A₂(X) be the number of **distinct** Hamiltonian-path counts at most X realized by tournaments with a vertex order having at most two backward arcs. Then, writing L=log₂ X,

    A₂(X) = L³/(12 log₂ 3) + O(L² log L).

The leading term comes entirely from crossed arcs with three positive gaps. In particular the earlier [cubic upper bound from sparse compression](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md) is sharp even for **distinct targets**, not just for labelled descriptions. This says nothing about infinitely many prime targets in the family.

## The dominant term retains two aggregate marks

For positive crossed gaps (x,y,z), use the [exact crossed count](https://github.com/eliottcassidy2000/math/blob/7a5af608d5cf16657ebeb136dd3625fb074b6b31/research/littlewood-chan-pak-two-reversed-arcs-crossed-nested-exact-count.md):

    H−1 = 2^(x+z+1) 3^y · (1+ε),
    ε = (2/3)^y (2^(−x)+2^(−z)).

Swapping x,z leaves H unchanged, so restrict to x≤z. If H≤X, then x,z,y=O(L). For an absolute C, all triples with x≥C log₂(L+2) are collision-free in this restricted set.

Indeed, suppose two such triples have the same H. Taking logarithms yields

    | (x+z−x′−z′) log 2 + (y−y′) log 3 | ≲ (L+2)^(−C),

where log in this linear form is natural. By [Matveev's linear-form bound, specialized to 2 and 3](https://iopscience.iop.org/article/10.1070/IM2000v064n06ABEH000314), any nonzero such form with integer coefficients bounded by O(L) has absolute value at least c(L+2)^(−D), for some fixed c,D>0. Choose C>D+1. The form must be zero for all sufficiently large L, and unique factorization of powers of 2 and 3 gives y=y′ and x+z=x′+z′. In the original exact formula the remaining sum 2^x+2^z is then equal for the two triples as well. Its product is already fixed, so the unordered pair is recovered as the two roots of a quadratic; x≤z removes the exchange ambiguity. The argument does not assert that the discarded small-x strip is collision-free.

## Count values, not descriptions

For crossed positive gaps, log₂ H differs from x+z+(log₂3)y by O(1), uniformly. The lattice count for x≤z is half the count in the full tetrahedron, up to O(L²) from the diagonal and boundary. That full count is L³/(6 log₂3)+O(L²), by comparing lattice cubes with the volume. There are only O(L² log L) triples with x<C log₂(L+2), so deleting them loses that many candidate values. The injectivity on the remaining set gives the lower estimate, whether or not any excluded triple duplicates one of those values.

All other patterns contribute only O(L²) descriptions relevant to X after trimming singleton strong components, by the sparse-compression bound. In the nested four-endpoint formula only y and x+z matter. A shared endpoint leaves only two gaps. Disjoint backward intervals give a product of two one-reversal counts, and the degenerate crossed patterns with a vanishing gap have at most two free gaps. This matches the upper estimate and proves the leading constant.

For an elementary exact subfamily, no logarithm estimate is needed: on 0<y<x<z, write u=ν₂(H−1)−1 and W=(H−1)/2^(u+1). Then u=x+y, v=ν₂(W−1)=z−x, and w=ν₂(W−1−2^v)=z−y. These give x=(u+w−v)/2, y=(u−w+v)/2 and z=x+v. This gives a direct cubic lower bound by itself and explains which three gap marks the full count retains.

Finally, for each fixed s, all but O_s(L²) of the distinct two-reversal counts up to X are **1 modulo 2^s**: once both outside crossed gaps are at least s, every nonconstant term in the crossed formula is divisible by 2^s. Thus the full sparse spectrum has both a sharp size and a strong residue concentration, without assuming equidistribution of primes.

## Exact checks

The example (x,y,z)=(2,1,3) has H=241. The elementary decoder is verified below on all strict triples through z=36, and the three-mark dominant identity is directly checked against Hamilton-path subset DP on small examples.

```js
function hp(n,E){const N=1<<n,A=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1));for(const [a,b] of E){A[a]^=1<<b;A[b]^=1<<a;}const d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++){const c=d[s*n+i];if(c)for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)d[(s|1<<j)*n+j]+=c;}let h=0;for(let i=0;i<n;i++)h+=d[(N-1)*n+i];return h;}
const H=(x,y,z)=>1n+(1n<<BigInt(y+1))*((1n<<BigInt(x))+(1n<<BigInt(z)))+
  (1n<<BigInt(x+z+1))*3n**BigInt(y);
function v2(x){if(x<=0n)throw Error("valuation");let n=0;while(!(x&1n)){x>>=1n;n++;}return n;}
let checks=0;
for(let z=3;z<=36;z++)for(let x=2;x<z;x++)for(let y=1;y<x;y++){
 const q=H(x,y,z)-1n,u=v2(q)-1,W=q>>BigInt(u+1),v=v2(W-1n),w=v2(W-1n-(1n<<BigInt(v)));
 if(u+w-v!==2*x||u-w+v!==2*y||x+v!==z)throw Error("decoder");
 if(x+y+z+4<=14){
  const a=0,c=x+1,b=c+y+1,d=b+z+1;
  if(BigInt(hp(d+1,[[a,b],[c,d]]))!==q+1n)throw Error("paths");
 }
 checks++;
}
if(checks!==7140||H(2,1,3)!==241n)throw Error("replay");
```
