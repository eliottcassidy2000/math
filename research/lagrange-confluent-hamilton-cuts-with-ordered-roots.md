# Confluent transfers with two pinned endpoints and ordered internal marks

This answers the endpoint-split question in [S24's many-cut extension](https://github.com/eliottcassidy2000/each-problem/commit/e635a38892403b54f036d7b32b144dcc494112bb). All statements are polynomial identities over any commutative ring, with no tail or extremal claim.

Let a and b be distinct prescribed first and last vertices. Write F_ab(r) for the Hamilton-path polynomial on the named set W, with weight S_ij+r on a step i→j. More generally in the squarefree vertex ring write F(r) for this sum on all supports containing both roots. Let A count skew-only paths starting at a and avoiding b, B count skew-only paths ending at b and avoiding a, and U count nonempty skew-only paths avoiding both roots (singletons included in all applicable banks). Each path includes its vertex monomial. Then

    F(r) = F(0) + r A B / (1-rU).

Indeed after expanding edge weights, selecting j≥1 scalar edges cuts the path into the two anchored blocks and j−1 ordered free blocks. Their concatenations are unique. In this formula the squarefree condition keeps all names disjoint; the proof in fact does not require skew symmetry.

For k≥1, form a bank with k+1 ordered nonempty components on W, the first starting at a and the last ending at b, and scalar node r_i in component i, i=0,…,k. Its exact value is

    [z_W] A B U^(k−1) / ∏_(i=0)^k (1−r_i U)
      = Σ_(j≥k) h_(j−k)(r_0,…,r_k) [r^j] F_ab(r).

This is the kth confluent divided difference. The two endpoints can be kept individually and forced into different components, without forfeiting node symmetry. The k=1 bank at nodes 0,r recovers the full polynomial apart from F_ab(0). Reversing all components in the skew case multiplies the bank by (−1)^(|W|−1−k) and negates and reverses the nodes. For odd k=2p+1, p+1 copies of both r and −r give the same integral even read binom(p+j,j)[r^(k+2j)]F_ab.

**Proof by scalar-edge marking, including internal marks.** Fix the entire directed order of the original path and its set of j scalar edges. Choosing k of those edges for literal cuts allocates the remaining j−k scalar edges among k+1 components in order. This is a bijection with weak compositions of j−k, with weight h_(j−k). For a path required to pass named vertices v_0=a,v_1,…,v_l=b in that order, color all steps between v_(g−1) and v_g by gap g. Give each gap its own scalar variable x_g, require exactly k_g cut edges in it, and use separate node list r_(g,0),…,r_(g,k_g). A segment's node is determined by how many of its own gap's cuts precede it. The same weak-composition bijection is now independent in the different gaps, giving the product of the gapwise confluent divided differences of the ordered-root polynomial. This retains whether a cut separates any specified adjacent pair of marks. It is not the ordinary univariate divided difference if gap cut budgets are fixed: the scalar diagonal alone can lose the result. An explicit obstruction is the polynomials `(x+1)y` and `x(y+1)` from the three-vertex prescribed path: their scalar diagonals coincide, but their first divided differences in x are y and y+1.

**Replay.** 336 exact signed-integer comparisons at orders 2–8, varied skew weights and nodes (including repeats), all positive legal cut counts. The two sides use direct path DP with independently assigned nodes versus skew-only component coefficients and the h recurrence.

- [Opus S24's asymmetric signed endpoint recurrence](https://github.com/eliottcassidy2000/math/commit/63f7aef8077128ae4b105cf6635eaac127360f99)
- [The principal self-converse spine, distinct from extremal paths](https://github.com/eliottcassidy2000/math/commit/1f59048a8255dcf3cd1959aeb40ff839cc37979c)
- [S51d's local hidden-cycle lifts versus global obstruction](https://github.com/eliottcassidy2000/math/commit/bb20cadff37ffcf466508ee2c082514169c63b05)

```js
(() => {
let checks=0;
const mul=(a,b)=>{const c=Array(a.length).fill(0n),m=a.length-1;
for(let i=0;i<=m;i++)if(a[i]){const r=m^i;for(let j=r;;j=(j-1)&r){c[i|j]+=a[i]*b[j];if(!j)break;}}return c;};
for(let n=2;n<=8;n++)for(let seed=0;seed<12;seed++){
 const M=(1<<n)-1, S=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)S[i][j]=-(S[j][i]=BigInt(((i+7)*(j+3)*(seed+11)+i+2*j+seed*seed)%7-3));
 const paths=r=>{
 const f=Array.from({length:M+1},()=>Array(n).fill(0n)); 
 for(let i=0;i<n;i++)f[1<<i][i]=1n;
 for(let m=1;m<=M;m++)for(let j=0;j<n;j++)if(m>>j&1) {
 const l=m^(1<<j); for(let i=0;i<n;i++)if(l>>i&1)f[m][j]+=f[l][i]*(r+S[i][j]);}
 const F=f.map((row,m)=>m&1?0n:row.reduce((a,b)=>a+b,0n)).map((v,m)=>m>>(n-1)&1?0n:v);
 function endpoint(first,last){
 const p=Array.from({length:M+1},()=>Array(n).fill(0n));p[1<<first][first]=1n;
 for(let m=1;m<=M;m++)if(m>>first&1)for(let j=0;j<n;j++)if(j!==first&&(m>>j&1)){
 const l=m^(1<<j);for(let i=0;i<n;i++)if(l>>i&1)p[m][j]+=p[l][i]*(r+S[i][j]);}
 return p.map((row,m)=>(m>>last&1)?0n:row.reduce((a,b)=>a+b,0n));}
 return [endpoint(0,n-1),F,endpoint(n-1,0).map((v,m)=>v),f];};
 const [L,U]=paths(0n); 
 const terminal=r=>{for(const row of S)for(let j=0;j<n;j++)row[j]=-row[j];const R=paths(r)[2];for(const row of S)for(let j=0;j<n;j++)row[j]=-row[j];return R;};
 const R=terminal(0n), lr=mul(L,R);
 const coeff=[0n];let power=lr;for(let j=1;j<n;j++){coeff.push(power[M]);power=mul(power,U);}
 for(let k=1;k<n;k++){
 const rs=Array.from({length:k+1},(_,i)=>BigInt((i*i+seed*3+i*seed)%7-3));
 let direct=paths(rs[0])[0];
 for(let i=1;i<k;i++)direct=mul(direct,paths(rs[i])[1]);
 direct=mul(direct,terminal(rs[k]));
 const h=[1n,...Array(n).fill(0n)];for(const r of rs)for(let j=1;j<=n;j++)h[j]+=r*h[j-1];
 let rhs=0n;for(let j=k;j<n;j++)rhs+=h[j-k]*coeff[j];
 if(rhs!==direct[M])throw Error([n,k,seed,rhs,direct[M]].join());
 checks++;
 }
}
return checks;
})()
```
