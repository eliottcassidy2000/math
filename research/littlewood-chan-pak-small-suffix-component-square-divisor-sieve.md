# A square-divisor sieve for small suffix components in the odd Chan–Pak lift

The [ordered-component transfer](https://github.com/eliottcassidy2000/math/blob/6e784689c9036e58976e45d73572f012ed9e485d/research/littlewood-chan-pak-odd-mirror-ordered-component-prime-sieve.md) gives a second prime sieve even when the whole marked shore is rigid. A suffix component B with gcd(H(B),D(B))=g>1 forces g² to divide the **full** lifted count H(Q)²+2K(Q,u)². Indeed its H-factor enters both H and the S term of K=(K+S)−S, while its D-factor enters K+S. This remains true with multiple suffixes.

An automorphism of B acts freely on its full paths and on its ordered covers by two paths (allowing empties): fixing either object fixes every vertex in its directed order. So |Aut(B)| divides H and D, but this only detects part of the obstruction. There are rigid examples at order five for which g=3 or g=13. The latter has H=13 and D=104; its arithmetical obstruction is not a symmetry divisor.

## Small strong suffix census

For each isomorphism class of nontrivial strong tournaments through order five, the triple (H,D,|Aut|) is:

| Order | (H,D,|Aut|) |
|---:|---|
| 3 | (3,12,3) |
| 4 | (5,32,1) |
| 5 | (9,84,1), (11,100,1), (15,108,3), (13,104,1), (15,120,5) |

These are singleton rows per isomorphism class except (9,84,1), which represents two classes. The replay counts labeled tournaments, filters for strong connectivity, computes all H of induced subtournaments by subset DP and multiplies complementary H to get D. Dividing by n!/|Aut| gives the stated class multiplicities.

Consequently any prime output whose unmarked strong suffix components have at most five vertices can use only the types (5,32,1) and (11,100,1), along with singleton components. The entire suffix therefore reduces to the diagonal factors

    P=5^a 11^b,    V=2^k 32^a 100^b.

Every nontrivial component before the marked one is already excluded by the prefix square factor, so this identifies all unmarked small component options. The odd lift still only produces its special norm-form counts, not unrestricted Chan–Pak coverage.

```js
function scan(n){const N=1<<n;
const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const perms=[];function walk(L,U){if(!U){perms.push(L);return;}for(let i=0;i<n;i++)if(U>>i&1)walk([...L,i],U^(1<<i));}walk([],N-1);
const hist={}, ex={};const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let x=0;x<1<<pairs.length;x++){
 const A=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(x>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
 let aut=0;for(const P of perms)if(pairs.every(([i,j])=>(A[i]>>j&1)===(A[P[i]]>>P[j]&1)))aut++;
 const dp=new Uint32Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 const h=[1];for(let s=1;s<N;s++){h[s]=0;for(let i=0;i<n;i++){const c=dp[s*n+i];h[s]+=c;if(c)for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)dp[(s|(1<<j))*n+j]+=c;}}
 let D=0;for(let s=0;s<N;s++)D+=h[s]*h[(N-1)^s];
 const g=gcd(h[N-1],D);let reach=1;for(let z=0;z<n;z++)for(let i=0;i<n;i++)if(reach>>i&1)reach|=A[i];let back=1;for(let z=0;z<n;z++)for(let i=0;i<n;i++)if(A[i]&back)back|=1<<i;
 if(reach!==N-1||back!==N-1)continue;
 const key=[aut,g,h[N-1],D].join(":");hist[key]=(hist[key]||0)+1;ex[key]??=[x,A,h[N-1],D];
}
return hist;
}
console.log([3,4,5].map(scan));
```
