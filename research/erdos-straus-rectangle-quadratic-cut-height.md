# A quadratic cut in the Erdős–Straus rectangle graph

For primes p≡1 mod 4 **every activated primitive rectangle joins a quadratic residue to a nonresidue modulo p**. This applies to both Type I and Type II marks in the [primitive rectangle dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/11a1138b02ef654051362c3fdcdc8d336071a021/number-theory/erdos-straus-primitive-rectangle-slope-escape.md). The cut is explicit and simultaneous over all scales, not just fixed slopes.

For a primitive pair (u,v), gcd(u,v)=1, a mark m divides u+v. The two activation tests are mp≡−1 mod 4uv or p≡−m mod 4uv. Either implies m≡3 mod 4, gcd(m,uv)=1 and p is prime to uv. The tests say respectively that p is the inverse of −m modulo 4uv or equals −m modulo 4uv. Hence the Kronecker symbols (p/uv) and (−m/uv) agree: check every odd prime factor by reduction and use modulo 8 if uv is even. Since m≡3 mod 4, quadratic reciprocity including the factor 2 yields
```
(uv/p) = (p/uv) = (−m/uv) = (uv/m) = (−u²/m) = −1.
```
In the last step v≡−u mod m and u is a unit. The reciprocity identity is valid also for nonsquarefree odd m, by the Jacobi symbol and the supplementary law at 2. Thus the two sides have opposite signs. In particular an odd cycle of active primitive rectangles is impossible on the same board, even if its marks come from both types.

## Size and density of the forbidden square block

If n_p is the least quadratic nonresidue mod p, every representation of 4/p needs a primitive side of size at least n_p. Thus the least-nonresidue problem gives a lower bound on the minimum rectangle height directly, not via placing p in a single residue class. The same initial interval [0,n_p−1] is a clique in the undirected Paley graph (all its nonzero differences are residues) whereas [1,n_p−1] is independent in the active rectangle graph. This is a literal shared quadratic character with two different edge rules.

The [Graham–Ringrose least-nonresidue lower bound](https://link.springer.com/chapter/10.1007/978-1-4612-3464-7_18), in the p≡1 mod 4 form used by [Alsulmi et al., §2](https://www.math.ksu.edu/~cochrane/research/gkconjpartI.pdf#page=8), gives infinitely many such primes with minimum primitive height Ω(log p · log log log p), if a representation exists. Under GRH, the analogous Montgomery bound gives Ω(log p · log log p). Neither claim asserts that the quadratic cut is sufficient to activate a rectangle or settles Erdős–Straus.

For any fixed integer B≥2, relative to primes p≡1 mod 4 the obstruction n_p>B has exact natural density 2^(-π(B)). Indeed require (ell/p)=+1 independently for each prime ell≤B. Among the two allowed classes mod 8 one is correct for ell=2; for every other ell, reciprocity selects half the units mod ell. CRT and the prime number theorem for the resulting fixed arithmetic progressions give the density. These primes all miss the entire B-by-B rectangle chart. This is a lower bound on the proportion missed, not an assertion that every prime outside that subset activates a chart of height B.

## Exact replay

The following scans 4,817,610 marked tests (p≤50,000 and sides≤40) and finds 14,885 Type I and 14,782 Type II activations, all crossing the cut.

```js
const check=()=>{
const N=50000,B=40, P=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!P[p])for(let j=p*p;j<=N;j+=p)P[j]=1;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const edges=[];
for(let u=1;u<=B;u++)for(let v=u;v<=B;v++)if(gcd(u,v)===1){
 const ds=[];for(let d=1;d<=u+v;d++)if((u+v)%d===0)ds.push(d);
 edges.push([u,v,4*u*v,ds]);
}
const pow=(a,n,p)=>{let x=1;for(;n;n>>=1){if(n&1)x=x*a%p;a=a*a%p;}return x;};
let checks=0,I=0,II=0;
for(let p=5;p<=N;p+=4)if(!P[p]){
 const sign=Array.from({length:B+1},(_,u)=>pow(u,(p-1)/2,p));
 for(const [u,v,M,D] of edges) for(const d of D){
 if((d*p+1)%M===0){I++;if((sign[u]*sign[v])%p!==p-1)throw Error("I");}
 if((p+d)%M===0){II++;if((sign[u]*sign[v])%p!==p-1)throw Error("II");}
 checks++;
 }}
return {checks,I,II};
};
const got=check();if(JSON.stringify(got)!=='{"checks":4817610,"I":14885,"II":14782}')throw Error(JSON.stringify(got));
console.log(got);
```
