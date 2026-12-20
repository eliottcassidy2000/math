# Transposing a forbidden rectangle changes which named parities are erased

On the restricted permutation chart with $r$ marked rows, $b$ marked columns and $k$ entries in their intersection, put a uniform spanning tree on the swap graph. Retain the parity of the number of swaps incident to each **row label**. Inverting the permutations transposes the graph, but turns this row statistic into a column statistic, not the new row statistic.

- The two transposed five-label charts of size **72** with forbidden rectangles $1\times2$ and $2\times1$ differ sharply. All 16 even row masks are exactly equiprobable for $1\times2$. For $2\times1$, no nonzero even shift preserves the law.
- For the five-label forbidden $2\times2$ chart on **36** states, no nonzero even shift preserves the law, either. The least total variation under an even nonzero shift is exactly **25/300189270593998242**, about $8.33\times10^{-17}$. The pair of marked rows attains this, as do the two weight-four masks omitting exactly one marked row.
- Requiring overlap one instead gives a **72**-state $2\times2$ chart. The marked singleton cuts now have nonzero Fourier coefficients, unlike in the 36-state chart.
- The six-label forbidden $2\times3$ chart on **144** states has an intermediate behavior: exactly those even shifts supported on the four unmarked rows preserve the law. Transpose it and the distribution again has no nonzero shift symmetry.

## Verification by signed cofactors

The source graphs are the [forbidden rectangle](https://github.com/eliottcassidy2000/math/blob/91923323d5ec647e96156abae5f5f8f7f9b546fb/research/cauchy-gilbreath-forbidden-rectangle-fence-tree-law.md) and [fixed overlap](https://github.com/eliottcassidy2000/math/blob/88a720017f44765af884268d4f74e38e2820c467/research/riemann-fixed-overlap-permutation-fence-tree-law.md) charts. This tests the row labels, not the three color totals whose categorical factorization was proved there. Compare also the [full-chart uniformity](https://github.com/eliottcassidy2000/math/blob/fe6129e74eda510798265a9ceba83ace3f1cb4e4/research/gauss-full-permutation-fence-uniform-prime-parity.md).

A parity character indexed by a row subset $T$ signs a swap $(ij)$ negatively just when exactly one of $i,j$ belongs to $T$. Its expectation is the signed reduced Laplacian determinant divided by the unsigned tree count. Subsets depend only on their numbers of marked and unmarked labels $(a,c)$ by permutation symmetry. Complementation preserves the character, so only $a+c\le n/2$ is needed. These are the nonconstant characters with nonzero expectation (together with complements):

| $n,r,b,k$ | $(a,c)$ |
|---|---|
| 5,1,2,0 | none |
| 5,2,1,0 | (0,2), (1,1) |
| 5,2,2,0 | (0,2), (1,1) |
| 5,2,2,1 | (0,2), (1,0), (1,1) |
| 6,2,3,0 | (1,0), (2,0) |
| 6,3,2,0 | (0,1), (1,1), (1,2), (2,1) |

A shift is invisible exactly if it has even intersection with each surviving query. The cross pairs form a connected graph, so retaining their characters already rules out nonzero invisible even shifts on five labels. On six labels with three marked rows, the unmarked singleton characters force all unmarked shift coordinates zero, then the cross pairs force the marked ones zero too. For the 36-state chart the two nonzero families have coefficients respectively $-8575/D$ and $-25/D$, where $D=450283905890997363$. Invert over the 16 even masks and test the 15 shifts to give the exact least variation above. These are finite repair-chart measures, not an estimate on consecutive primes.

## Integer replay
```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
const det=a=>{let p=1n,s=1n;for(let k=0;k<a.length-1;k++){let l=k;while(l<a.length&&!a[l][k])l++;if(l===a.length)return 0n;if(l!==k){[a[k],a[l]]=[a[l],a[k]];s=-s;}let d=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*d-a[i][k]*a[k][j])/p;p=d;}return s*a.at(-1).at(-1);};
function test(n,r,b,k){
 const Q=perm([...Array(n).keys()]).filter(x=>x.slice(0,r).filter(y=>y<b).length===k);
 const ix=new Map(Q.map((x,i)=>[x.join(),i])),E=[];
 Q.forEach((x,v)=>{for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const y=x.slice();[y[i],y[j]]=[y[j],y[i]];const w=ix.get(y.join());if(w>v)E.push([v,w,i,j]);}});
 const vals=[];
 for(let a=0;a<=r;a++)for(let c=0;c<=n-r;c++)if(a+c<=n/2){
  const t=((1<<a)-1)|(((1<<c)-1)<<r),L=Q.map(()=>Q.map(()=>0n));
  for(const [k,w,i,j] of E){const d=((t>>i^t>>j)&1)?-1n:1n;L[k][k]+=d;L[w][w]+=d;L[k][w]-=d;L[w][k]-=d;}
  const z=det(L.slice(1).map(row=>row.slice(1)));if(z)vals.push([a,c,String(z)]);}
 return [n,r,b,k,Q.length,vals];
}
const inputs=[[5,1,2,0],[5,2,1,0],[5,2,2,0],[5,2,2,1],[6,2,3,0],[6,3,2,0]];
const expected=["00","00 02 11","00 02 11","00 02 10 11","00 10 20","00 01 11 12 21"];
const results=inputs.map(x=>test(...x));
for(let i=0;i<inputs.length;i++)
 if(results[i][5].map(([a,c])=>''+a+c).join(' ')!==expected[i])throw Error('spectrum');
const raw=results[2][5],N=BigInt(raw[0][2]),pc=x=>x.toString(2).replace(/0/g,'').length;
const D=450283905890997363n;
if(BigInt(raw[1][2])*D!==-8575n*N||BigInt(raw[2][2])*D!==-25n*N)throw Error('cofactors');
const even=Array.from({length:32},(_,i)=>i).filter(i=>pc(i)%2===0),w=[];
for(const x of even){
 w[x]=N;
 for(let t=1;t<32;t++)if(pc(t)===2){
  const a=pc(t&3),z=raw.find(q=>q[0]===a&&q[1]===2-a)?.[2]??0;
  w[x]+=(pc(t&x)%2?-1n:1n)*BigInt(z);
 }
}
let best=32n*N,W=[];
for(const u of even.slice(1)){
 const v=even.reduce((s,x)=>{let z=w[x]-w[x^u];return s+(z<0n?-z:z);},0n);
 if(v<best){best=v;W=[];}if(v===best)W.push(u);
}
if(best*300189270593998242n!==25n*32n*N||W.join()!=='3,29,30')throw Error('TV');
```
