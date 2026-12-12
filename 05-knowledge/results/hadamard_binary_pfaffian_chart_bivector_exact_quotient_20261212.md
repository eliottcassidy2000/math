# Every alternating bivector is a physical zero-seam chart in one common gauge

[Littlewood's six-chart construction](littlewood_binary_six_spoke_mixed_pfaffian_six_charts_20261212.md) used six different bivectors but the same degree-one coefficient. This common gauge is available at every even width. It gives an exact reduction of universal fixed-XOR mixed-read compression to a problem in the space of alternating bivectors, without any additional physical lift constraint.

Let a chart have k columns v_i in a vector space V over a finite field K of characteristic two. Write
```
s = sum_i v_i,
b = sum_(i<j) v_i ∧ v_j.
```
Its exterior word is exactly (1+s) Exp(b), where Exp(b)=sum_j b^[j] is the divided-power exponential (the coefficient of any indicated even index set is the corresponding principal Pfaffian of b). In formal independent columns this follows by counting matchings: an even subset is counted (2j−1)!! times, and an odd subset selects one singleton in an odd number of ways. Both counts are odd; specialize the formal columns to prove the identity generally. In particular all word coefficients are already encoded by (s,b), and degrees one and two recover that pair.

## Exact minimum number of columns

Let r=rank b and W=im b, with b viewed as a map V*→V. The minimum number of columns is
```
0       if (s,b)=(0,0);
r       if 0≠s∈W;
r+1     otherwise.
```
Rank requires at least r. At exactly r>0 the columns have to be independent, so their sum is nonzero and is in W. Conversely on r formal columns the standard bivector J=I+11^T is nondegenerate, since r is even, and the column sum is the nonzero vector 1. A linear isomorphism transporting J to b on W can simultaneously send 1 to any chosen nonzero s∈W: after any first isomorphism apply a symplectic transformation for the nondegenerate inverse form on W, which is transitive on its nonzero vectors.

For b≠0 choose a Darboux summand p∧q of b. If s=0 or s∉W, the rank of b'=b+p∧s is still r, and p is in its image: replace q by q+s in that one Darboux summand, retaining independence. Build the r-column chart for (p,b'), then append p+s. The sum becomes s and the new bivector becomes b'+p∧(p+s)=b. Rank zero is immediate. Pad with zero columns to reach any larger physical width.

This also counts the possible exterior words at any width. If N_(d,r) counts bivectors of rank r in dimension d, at k>=1 the count is
```
q^d Σ_(r even, r<k) N_(d,r) + [k even] N_(d,k)(q^k−1).
```
Here N_(d,r) is the Gaussian binomial for the support times |GL(r,q)|/|Sp(r,q)|. This is a count of retained exterior words, not of chart matrices or unlabeled tournaments.

## The exact binary quotient for a pure mixed read

Fix even k>0 and k formal original columns. Fix any single nonzero s0 in their span. Every alternating bivector b on that k-space has a k-column lift with s=s0: at full rank the entire space is its support, and at lower rank at most k−1 columns suffice. Thus for this problem one can work with b alone and lift only the final candidate bank.

For a universal fixed XOR of zero-new–new charts, the target full mixed read can hold only if the even exterior portions XOR to the pure k-dimensional volume. Indeed use the original columns as k distinct old labels. For each even subset select a fixed matching on its complement. The coefficient of that old-edge monomial at the corresponding matching degree is precisely the subset's exterior coefficient. Uniqueness of squarefree Boolean monomials recovers it from the universal half-polynomial response, as in Littlewood's argument. Conversely if the bivector exponentials XOR to volume, lift all charts in the one gauge s0. The total odd part is then s0∧volume=0, giving the full exterior identity and the physical read. Therefore the minimum number of charts is *exactly* the minimum number of alternating bivectors whose divided-power exponentials XOR to volume. One can also translate every bivector by the same b0 to make the first zero, because Exp(b0) multiplies volume by one.

The original search was over k-by-k binary column maps. The canonical search is over binomial(k,2) bits per chart (64 → 28 at eight spokes), with no further odd-side tests. It does not decide the optimum at eight spokes.

## Exhaustive replay

74,678 words from literal binary column sequences through dimension four. The replay checks the full exterior word on collision of (s,b), then compares all pairs with the predicted first feasible width.
```js
function rank(B){B=B.slice();let r=0;for(let j=0;j<B.length;j++){let i=r;while(i<B.length&&!(B[i]>>j&1))i++;if(i===B.length)continue;[B[i],B[r]]=[B[r],B[i]];for(let l=r+1;l<B.length;l++)if(B[l]>>j&1)B[l]^=B[r];r++;}return r;}
function word(n,L){let w=1;for(const v of L){let h=w;for(let b=0;b<1<<n;b++)if(w>>b&1)for(let i=0;i<n;i++)if((v>>i&1)&&!(b>>i&1))h^=1<<(b|(1<<i));w=h;}return w;}
for(let n=1;n<=4;n++){
 const m=1<<n,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const key=(s,b)=>s|(b<<n), mins=new Map, words=new Map;
 let cases=0;
 for(let k=0;k<=n+1;k++){
  if(n===4&&k===5)break;
  for(let t=0;t<m**k;t++){
   const L=Array.from({length:k},(_,i)=>(t>>(n*i))&(m-1)),w=word(n,L);
   let s=0,b=0;for(let i=0;i<n;i++)s|=((w>>(1<<i))&1)<<i;
   E.forEach(([i,j],l)=>b|=((w>>((1<<i)|(1<<j)))&1)<<l);
   const a=key(s,b);if(words.has(a)&&words.get(a)!==w)throw Error("lost higher term");words.set(a,w);if(!mins.has(a))mins.set(a,k);cases++;
  }
 }
 for(let b=0;b<1<<E.length;b++){
  const R=Array(n).fill(0);E.forEach(([i,j],l)=>{if(b>>l&1){R[i]|=1<<j;R[j]|=1<<i;}});
  const r=rank(R),span=new Set([0]);for(const row of R)for(const x of [...span])span.add(x^row);
  for(let s=0;s<m;s++){const want=(!s&&!r)?0:((s&&span.has(s))?r:r+1), got=mins.get(key(s,b));
   if(want!==(got??n+1))throw Error(JSON.stringify({n,b,s,want,got}));
  }
 }
 console.log({n,cases,words:words.size});
}
```
