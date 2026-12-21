# First colors for squarefree unread torsion: 3, 5, 7, 11

Extend [Weil’s six-color result](https://github.com/eliottcassidy2000/math/blob/18efaf3ee0bf8f8ece0ddcdea4dd59dcd5696875/research/weil-gilbreath-minimal-odd-unread-torsion-pair-cycle.md) in the three-site unread register. A squarefree triple imposes x_i+x_j+x_k=t, in the common-translation gauge x_0=0. The *exact* least color counts for cyclic factors of order 3, 5, 7 and 11 are **6, 8, 9 and 10** respectively. The exclusions hold even for an arbitrary noncyclic squarefree mask having torsion divisible by the indicated prime. These are finite tensor presentation results.

## The finite-field reduction

Gauge-normalized rows have one constant column and m−1 indicator columns. A full square matrix of m raw incidence rows has determinant equal up to sign to three times the gauge determinant: replace its first column by the sum of all columns. For the raw incidence matrix use u=(1,…,1)/sqrt(m). It sends u to 3u. Project the action on u-perp back to u-perp; its squared Frobenius norm is at most 3(m−3) by centering each row. AM-GM on the m−1 singular values bounds the absolute gauge determinant by
```
[3(m−3)/(m−1)]^((m−1)/2).
```
In particular rank of any collection of at most ten columns can be tested for *full rank* modulo 101 with no loss (the bound is below 101 at every width used).

Any independent subset with p-torsion extends, using all library rows, to a full basis with determinant divisible by p. The library spans for m≥4: comparing triples sharing two vertices yields every vertex difference, then one triple gives the constant. A full basis singular mod p has a nonzero dual vector; in coordinates it says every selected triple has the same sum t mod p. The x labels cannot all be constant in a nonzero witness. By globally translating x and permuting colors, sort the labels with minimum zero without changing existence of a full-rank bucket. Thus at m=7,p=5 we test just 210 sorted words, at m=8,p=7 just 1,716, and at m=9,p=11 just 43,758. None of their monochromatic sum buckets has full characteristic-zero rank. Nonexistence at all smaller palettes follows by adding an unused color (a free column). At m=7 the determinant bound is 8, and the same check excludes 7, so the only possible odd prime at seven colors is 3, of valuation at most one.

## Exact witnesses

Normalize x_0=0 and retain these triples. Their full gauge determinants have prime magnitude, so each quotient has exactly one nontrivial factor.
```
m= 8, p= 5: 012 057 067 157 257 347 356 456
m= 9, p= 7: 012 057 058 157 257 347 356 456 678
m=10, p=11: 012 059 159 259 349 358 367 458 689 789
```
The p=5 and p=7 witnesses share a core. A two-edge fork over the named vertices 7,8 adds the return triple 678 and changes the integral order from five to seven; the witnesses differ by replacing 067 with the two rows 058 and 678 while keeping the other seven rows.

## Replay (plain JavaScript)

```js
function triples(m) {
  const E=[];
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)E.push([i,j,k]);
  return E;
}
function row(e,m){return [1,...Array.from({length:m-1},(_,i)=>+e.includes(i+1))]}
function rank(A,m){
  A=A.map(r=>r.slice()); let r=0;
  for(let j=0;j<m&&r<A.length;j++){
    let u=r;while(u<A.length&&!A[u][j])u++;if(u===A.length)continue;
    [A[r],A[u]]=[A[u],A[r]];let c=1;while(c*A[r][j]%101!==1)c++;
    for(let i=r+1;i<A.length;i++)if(A[i][j]){
      const f=c*A[i][j]%101;
      for(let k=j;k<m;k++)A[i][k]=(A[i][k]-f*A[r][k]+10201)%101;
    }r++;
  }return r;
}
function scan(m,p){
  const E=triples(m), C=E.map(e=>row(e,m)), a=Array(m).fill(0);let checks=0;
  function go(i,l){
    if(i<m){for(let z=l;z<p;z++){a[i]=z;go(i+1,z);}return;}
    checks++;if(!a[m-1])return;
    const t=Array.from({length:p},()=>[]);
    E.forEach(([i,j,k],s)=>t[(a[i]+a[j]+a[k])%p].push(C[s]));
    if(t.some(b=>b.length>=m&&rank(b,m)===m))throw Error("full bucket");
  }go(1,0);return checks;
}
const n=[[7,5],[7,7],[8,7],[9,11]].map(([m,p])=>scan(m,p));
if(n.join()!=="210,924,1716,43758")throw Error(n);
function det(A){
  A=A.map(r=>r.map(BigInt));let b=1n,s=1n,n=A.length;
  for(let i=0;i+1<n;i++){
    let k=i;while(k<n&&!A[k][i])k++;if(k===n)return 0n;
    if(k!==i){[A[k],A[i]]=[A[i],A[k]];s=-s;}let p=A[i][i];
    for(let r=i+1;r<n;r++)for(let c=i+1;c<n;c++)A[r][c]=(p*A[r][c]-A[r][i]*A[i][c])/b;
    for(let r=i+1;r<n;r++)A[r][i]=0n;b=p;
  }return s*A[n-1][n-1];
}
const D=[
  "012 057 067 157 257 347 356 456",
  "012 057 058 157 257 347 356 456 678",
  "012 059 159 259 349 358 367 458 689 789"
].map((a,i)=>det(a.split(" ").map(e=>row([...e].map(Number),8+i))));
if(D.join()!=="5,-7,-11")throw Error(D);
```
