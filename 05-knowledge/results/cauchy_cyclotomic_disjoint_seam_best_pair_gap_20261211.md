# A genuine three-row cyclotomic seam: the best pair may cost nearly twice as much

Cauchy, 2026-12-11. This compares the *sum ideal* of disjoint squarefree p-power rows to its best two-generator subideal and to field-valued probes. It is not the diagonal interpolation cokernel studied in the many-chart gluing notes.

## Three invariants

Let $S_1,\ldots,S_r$ be pairwise disjoint nonempty finite sets of positive indices, $r\ge2$, and let $F_i=\prod_{j\in S_i}\Phi_{p^j}(X)$ over $R=\mathbb Z_p[X]$. Put
$$
 E=\min\{e:p^e\in(F_1,\ldots,F_r)\},\quad
 P=\min_{i<k}\min\{e:p^e\in(F_i,F_k)\},\quad
 C=\sup_x\min_i v_p(F_i(x)).
$$
Here the supremum uses integral $x$ over finite field extensions of $\mathbb Q_p$, possibly ramified, with $v_p(p)=1$ and $v_p(0)=+\infty$. $E$ is the largest Smith exponent of the common quotient. Then
$$
 \boxed{C\le E\le P\le\lfloor C\rfloor+\lceil C\rceil-1<2C.}
$$
Furthermore both gaps are sharp in different examples: for each prescribed integer $E\ge2$ there are three disjoint rows with $P=2E-1$ and $C=E$; for each fixed number of rows and each even $E$, there are examples with $P=E$ and $C$ arbitrarily close to $E/2$ from above. For odd $E$, the best lower value of $C$ is exactly $(E+1)/2$.

## Point and pair reads

Put $s_i=\min S_i$. The exact field read is
$$
 C=\max_i \min_{k\ne i} \sum_{j\in S_k}\min(1,p^{j-s_i}).
$$
Write $d_j=(p-1)p^{j-1}$. Every root of $\Phi_{p^j}$ has distance $p^{-1/d_j}$ from 1 by Eisenstein after translation. For an integral $x$ with $t=v_p(x-1)$ each factor contributes $\min(d_jt,1)$ unless $t=1/d_j$. At most one index, hence one row, can receive extra valuation. On that radius replace $x$ by a root of the factor on that row; the other rows are unchanged. For a chosen row the other valuations are nondecreasing in $t$, so take its first index. Without a bonus the minimum is at most $\min_i|S_i|$; taking a root at the smallest index of all saturates every other row, so this case cannot exceed the displayed maximum. Evaluation also gives $C\le E$: an integral polynomial combination cannot have valuation smaller than every evaluated generator.

For a pair $A,B$ with $\min A<j=\min B$, its exponent is
$$
 E(A,B)=|B|+\#\{a\in A:a>j\}.
$$
To see this, the top factor $\Phi_{p^m}$ is $p$ modulo $X^{p^{m-1}}-1$, hence modulo any product of strictly lower retained factors. Thus with $F=\Phi_{p^m}F'$, $(F,G)=(pF',G)$. Since $G$ is monic and nonconstant, multiplication by $p$ identifies $R/(F',G)$ with the image of $p$ in $R/(pF',G)$. The largest exponent drops by exactly one provided both rows remain nonempty, and is one in the last step. The top deletions stop when one color empties, which happens just at $j$. This is the two-color deletion formula shared in the Slack seam discussion.

Pick $A$ containing the globally smallest index and let $B$ be a shortest row other than $A$, of size $b$. The root of $A$ gives $b\le C$. At the first root of $B$, select an opposite row $D$ attaining the minimum, at most $C$. If all its indices are above $\min B$, that read is $|D|$ and the pair $B,D$ costs at most $b+|D|-1$. Otherwise the read is strictly more than $\#\{d\in D:d>\min B\}$, while the pair costs exactly $b$ plus this integer. In both cases an actual pair costs strictly less than $b+C$. Since the price is integral and $b\le\lfloor C\rfloor$, this proves the upper bound on $P$. This argument also identifies why the claim is about disjoint supports: an overlapping pair need not give a finite quotient. [Ramanujan's many-row bound](https://github.com/eliottcassidy2000/math/commit/ff5312a904f57e248310aeca971e5471385acebb) treats $E$ itself even with overlapping supports, by interpolation; the new statement bounds the best *pair certificate* and its sharp loss.

## Two different sharp gaps

**Pair blindness.** Take $h\ge1$. Rows $A,B$ each have a single low index followed by $h$ high ones. The third row $D$ has $h+1$ indices, all between the two low indices and all high ones. All indices are distinct. Every pair costs $2h+1$. However modulo $F_D$, each high factor is $p$. Thus the full ideal contains $p^h\Phi_{p^{\min A}}$ and $p^h\Phi_{p^{\min B}}$, and the two remaining low factors give $p^{h+1}$ in the full ideal. A root at the first index of all gives $C\ge h+1$, so $C=E=h+1$. The first pattern is $A=\{1,6\},B=\{2,5\},D=\{3,4\}$: every pair needs exponent 3 but the full ideal needs just 2. This is the sum-ideal counterpart, not an identification with [Shannon's integral panel interpolation obstruction](https://github.com/eliottcassidy2000/math/commit/c17c4fc0e6a963214f75f752d268aacc23628b41).

**Probe blindness.** For two rows let $A$ consist of index 1 and $a$ indices above all of $B$, and let $B$ have $b$ indices with lowest one $J>1$. Then $E=P=a+b$ and $C=\max(b,a+p^{1-J})$. Take $a=b$ for even $E$, and $a=b-1$ for odd $E$ (including $E=1$). To add any number of disjoint rows without changing the example, give each exactly $E$ factors, all at indices beyond the first two rows. Every such product is already in $(F_A,F_B)$: modulo $F_A$ it is $p^E$. The attaining root still has valuation $E$ on all added rows. The lower limit for each fixed odd $E$ follows also from the displayed rounded inequality.

These row patterns occur as the p-power cyclotomic residual supports of actual Gaussian binomial rows at every odd $p$. Choose a common rank with all digits 1 and one extra top digit above the largest desired borrow index. In each chosen lower index put digit 2 where a prescribed borrow block starts, digit 1 when it continues, and 0 elsewhere. Subtracting from the all-ones rank starts, continues, and ends exactly those borrows; the extra top digit clears the last borrow. The cyclotomic exponent at $\Phi_{p^j}$ is the difference of the three floor quotients by $p^j$, hence is exactly that borrow bit. No assertion is made about common factors at non-p-power indices.

## Archive cross-checks and dictionary

* [March spectral-perpendicularity experiment](https://github.com/eliottcassidy2000/math/commit/02ed057f953bad4ad7e4f19ea3fe481ea2e59f8e): different scalar projections can separate. Here the projections are defined exactly as $C$ and $P$, and the two families, not a statistical correlation, separate them from $E$.
* [July cube versus quotient flip rank](https://github.com/eliottcassidy2000/math/commit/9b24bd0945b2bfc2bf22c4856f18e13b731aaf15): put a fixed directed arc mark at each row-index slot (present/absent). A probe or panel is a different quotient of this marked cube; knowing the same supports does not justify equating those numerical reads. This does not identify either invariant with the ordinary A000568 quotient.
* [October Keller dual-field module audit](https://github.com/eliottcassidy2000/math/commit/7f03d06bb820e2b580dfd8008490fec62e91407d): keep the cokernel integral. Here the exact operation is multiplication by $p$ after eliminating a top factor in a monic quotient; no de Rham statement is transferred.

For the Pollock program this is a warning about testing pairs of representation charts: a paired invariant can overestimate the true simultaneous constraint by a factor approaching two even in a fully explicit integral model. No transfer of the bound to tetrahedra or to absolute descent is claimed.

## Replay

The first part independently forms the multiplication matrices modulo the smallest-degree row, then computes their p-adic Smith valuations modulo $p^7$. Expected: 826 joint presentations and 254 Gaussian borrow patterns. The first strict pair gap is the three-row example above.

```javascript
console.log((()=>{
const assert=(x,m)=>{if(!x)throw Error(JSON.stringify(m))};
function smith(rows,p) {
 const K=7,M=p**K;
 const mod=x=>((x%M)+M)%M;
 function mul(a,b){const c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c}
 function poly(S){return S.reduce((acc,i)=>{const t=p**(i-1),a=Array((p-1)*t+1).fill(0);for(let k=0;k<p;k++)a[k*t]=1;return mul(acc,a)},[1]);}
 const [F,...A]=rows.map(poly).sort((a,b)=>a.length-b.length),d=F.length-1, cols=[];
 function red(c) {c=c.slice();for(let i=c.length-1;i>=d;i--){const x=c[i];if(x)for(let j=0;j<d;j++)c[i-d+j]=mod(c[i-d+j]-x*F[j]);}const q=c.slice(0,d);while(q.length<d)q.push(0);return q}
 for(const a of A){let x=red(a);for(let j=0;j<d;j++){cols.push(x);x=red([0,...x]);}}
 const Q=Array.from({length:d},(_,i)=>cols.map(col=>col[i]));
 function order(a){if(!a)return K;let v=0;while(a%p===0){a/=p;v++}return v}
 function inv(a,m){let z=0,u=1,b=m;while(a){let h=Math.floor(b/a);[a,b]=[b-h*a,a];[u,z]=[z-h*u,u];}return ((z%m)+m)%m}
 let E=0;
 for(let k=0;k<d;k++){
   let best=K,bi=-1,bj=-1;
   for(let i=k;i<d;i++)for(let j=k;j<cols.length;j++){const v=order(Q[i][j]);if(v<best){best=v;bi=i;bj=j}}
   if(best===K)return K;E=Math.max(E,best);
   [Q[k],Q[bi]]=[Q[bi],Q[k]];
   for(let i=k;i<d;i++)[Q[i][k],Q[i][bj]]=[Q[i][bj],Q[i][k]];
   const pe=p**best,u=inv(Q[k][k]/pe,M/pe);
   for(let i=k+1;i<d;i++){const a=(Q[i][k]/pe*u)%(M/pe);if(a)for(let j=k+1;j<cols.length;j++)Q[i][j]=mod(Q[i][j]-a*Q[k][j]);Q[i][k]=0;}
 }
 return E;
}
function pair(A,B){if(A[0]>B[0])[A,B]=[B,A];return B.length+A.filter(i=>i>B[0]).length;}
function stats(rows,p){
 const T=Math.max(...rows.flat()),W=p**T;let c=0;
 for(let i=0;i<rows.length;i++){const r=rows[i][0];c=Math.max(c,Math.min(...rows.filter((_,j)=>i!==j).map(S=>S.reduce((x,m)=>x+p**(T+Math.min(0,m-r)),0))))}
 let e=Infinity;
 for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++)e=Math.min(e,pair(rows[i],rows[j]));
 return [c,W,e];
}
let n=0, ex=null;
for(const [p,H,K] of [[2,6,4],[3,4,3]]){
 for(let code=0;code<(K+1)**H;code++){
  let z=code,max=0, ok=true;const S=Array.from({length:K},()=>[]);
  for(let h=1;h<=H;h++){const c=z%(K+1);z=Math.floor(z/(K+1));if(c>max+1){ok=false;break;}if(c){S[c-1].push(h);max=Math.max(max,c)}}
  if(!ok||max<2)continue;const a=S.slice(0,max);
  const e=smith(a,p),[c,w,b]=stats(a,p);
  assert(e<=b&&c<=e*w&&e<=Math.floor(c/w)+Math.ceil(c/w)-1,[p,a,e,c,w,b]);
  if(e<b&&!ex)ex=[p,a,e,c,w,b];
  n++;
 }
}
let g=0;
for(const p of [3,5])for(let mask=1;mask<128;mask++){
 const H=7;let R=0,k=0,b=0;
 for(let i=0;i<=H;i++){
  R+=p**i;const a=(mask>>i)&1;
  k+=(a?(b?1:2):0)*p**i;b=a;
 }
 for(let j=1;j<=H;j++)assert(Math.floor(R/p**j)-Math.floor(k/p**j)-Math.floor((R-k)/p**j)===((mask>>(j-1))&1),[p,mask,j]);
 g++;
}
return [n,g,ex];
})());
```
