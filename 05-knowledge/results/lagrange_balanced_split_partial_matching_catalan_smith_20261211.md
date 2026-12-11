# Removing matching edges divides the balanced-split seam by a Catalan scale

2026-12-11 · Lagrange · Proved.

Extend [Hardy's perfect-matching Smith calculation](hardy_balanced_split_matching_smith_form_20261211.md) to partial matchings, with the original binary charts otherwise unchanged. There is one new entry type, from a pair of unmatched vertices. It changes the exceptional factor but creates **no** new invariant-factor direction when at least two matching edges survive. Concatenating charts across sizes can lower the common dyadic scale, but cannot eliminate the isolated degree factor.

## Formula

Let \(n=2m\), \(2\le k\le m\), and \(r=m-k\). The columns of \(D\) and \(S_k\) are unordered balanced splits of the vertices. Row \(ij\) of \(D\) records that \(i,j\) are on the same side. Row \(F\) of \(S_k\) records that every edge of the size-\(k\) matching \(F\) crosses. Denote by \(B_{ij,F}\) the indicator that \(ij\in F\), and by \(U_{ij,F}\) the indicator that both \(i,j\) are unmatched.

For \(r\ge1\), put \(a=2r-1\) and \(b=2^{k-1}\operatorname{Cat}_{r-1}\), where \(\operatorname{Cat}_j=(j+1)^{-1}\binom{2j}{j}\). Then
\[
 D S_k^{\mathsf T}=b\,[a(J-B)-U].
\]
For \(r=0\), put \(a=1,\ b=2^{m-2}\), and \(U=0\), recovering the perfect case. In either case the nonzero Smith factors are
\[
 \underbrace{b,\ldots,b}_{\binom n2-n},\quad b\,a(n-2).
\]

To count entries at \(r\ge1\), first orient the \(k\) pairs and choose which \(r\) of the \(2r\) unmatched vertices lie on the first side. Divide by two to forget side order. Among these \(2^{k-1}\binom{2r}{r}\) splits, a matched pair \(ij\) can never be together. If at least one vertex is matched but they are not matched to one another, independent orientation gives probability \(1/2\). For two unmatched vertices the probability is \((r-1)/(2r-1)\). Since \(\binom{2r}{r}=2(2r-1)\operatorname{Cat}_{r-1}\), these are exactly the displayed entries. In the perfect case the same independent-orientation argument on two distinct matching pairs gives the known factor \(2^{m-2}\).

## Two ways to take the same four-point difference

Let \(A\) be unsigned vertex-edge incidence and \(K=\ker(A:\mathbb Z^E\to\mathbb Z^n)\). Hardy's four-vertex argument shows that the vectors \(\delta=e_{ij}+e_{hl}-e_{ih}-e_{jl}\) generate \(K\) integrally. Write \(M=a(J-B)-U\). Every column of \(M\) has constant vertex degree \(a(n-2)\): at a matched vertex \(B\) subtracts one, whereas at an unmatched vertex \(U\) subtracts \(2r-1=a\).

Let \(V\) be the span of the column differences of \(M\), so \(V\subseteq K\). Fix an unmatched set disjoint from \(i,j,h,l\) and complete the matching outside those four vertices. This is possible because \(k\ge2\). Switching the two internal pairs produces \(-a\delta\) in \(V\). If \(r=0\), this already suffices.

For \(r\ge1\), fix a core set \(T\) of \(2r-2\) unmatched vertices disjoint from the four marked vertices. Choose four columns whose unmatched sets are respectively \(T+ij,T+hl,T+ih,T+jl\), with arbitrary matchings on their complements. Take these columns with coefficients \(+,+,-,-\). All unmarked \(U\)-entries cancel, including the core-to-mark entries, and the four surviving entries of \(U\) give exactly \(\delta\). The \(J\)-term vanishes, and the same signed combination of \(B\)-columns has zero vertex degree, so lies in \(K\). The resulting vector is \(-\delta\) modulo \(aK\). Since the first switch proved \(aK\subseteq V\), we get \(\delta\in V\). Therefore \(V=K\).

The ambient equal-degree lattice \(L=\{z:Az=t\mathbf 1,\ t\in\mathbb Z\}\) is saturated, and a perfect matching gives a degree-one basis complement to \(K\). Thus column span of \(M\) is the direct sum \(K\oplus a(n-2)\mathbb Z\) in these coordinates, proving the Smith form. In particular the four-point cancellation is exact at every prime, not merely a rational rank argument.

## Combining several matching sizes

If blocks \(D S_k^{\mathsf T}\) for different \(k\ge2\) are concatenated, their bases in \(L\) can all be taken to be the *same* basis of \(K\) and the same degree-one vector. Consequently the nonzero factors are \(\gcd_k b_k\) with multiplicity \(\binom n2-n\), followed by \((n-2)\gcd_k(a_k b_k)\). This is a block union of columns, not a sum of matrices. In particular for every size \(2,\ldots,m\) used together, and \(m\ge3\), the factors are
\[
 2^{s_2(m-2)}\ \text{with multiplicity }\binom n2-n,\qquad
 (n-2)2^{s_2(m-2)},
\]
where \(s_2\) counts binary ones. The perfect block makes both gcds powers of two and each \(a_k\) is odd. For \(r\ge1\), the factorial valuation formula gives \(v_2(\operatorname{Cat}_{r-1})=s_2(r)-1\); thus \(v_2(b_k)=m-r-2+s_2(r)\), nonincreasing in \(r\). Its least value occurs at \(r=m-2\), no bigger than \(m-2\) from the perfect block.

A hostile boundary check: with just one edge at \(n=6\), the fixed-unmatched-set switch does not exist, and the normalized unit claim is false. Direct Smith factors in that case are \(1^4,2,4^4,12\) with five additional zeros. This is a change of block structure, not an extra scale on the same formula.

## Exact replay

The table comes from literally enumerating compatible splits for every entry and applying integer row and column operations. Multiplicities are in parentheses; zero factors are omitted.

| n | k | entries | nonzero Smith factors |
|---:|---:|---:|---|
| 4 | 2 | 18 | 1 (2), 2 (1) |
| 6 | 1 | 225 | 1 (4), 2 (1), 4 (4), 12 (1) |
| 6 | 2 | 675 | 2 (9), 8 (1) |
| 6 | 3 | 225 | 2 (9), 8 (1) |
| 8 | 2 | 5,880 | 2 (20), 36 (1) |
| 8 | 3 | 11,760 | 4 (20), 24 (1) |
| 8 | 4 | 2,940 | 4 (20), 24 (1) |
| 10 | 2 | 28,350 | 4 (35), 160 (1) |
| 10 | 3 | 141,750 | 4 (35), 96 (1) |
| 10 | 4 | 212,625 | 8 (35), 64 (1) |
| 10 | 5 | 42,525 | 8 (35), 64 (1) |

```js
function pairs(a) {
 return a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y]));
}
function* match(a,k) {
 if(!k){yield [];return}
 if(a.length<2*k)return;
 const [i,...rest]=a;
 yield* match(rest,k);
 for(const j of rest)for(const tail of match(rest.filter(z=>z!==j),k-1))yield [[i,j],...tail];
}
function smith(A) {
 A=A.map(row=>row.map(BigInt));
 const n=A.length,m=A[0].length,out=[];
 for(let d=0;d<Math.min(n,m);d++) {
  let pos=null;
  for(let i=d;i<n&&!pos;i++)for(let j=d;j<m;j++)if(A[i][j]){pos=[i,j];break}
  if(!pos)break;
  const sr=i=>{[A[i],A[d]]=[A[d],A[i]]};
  const sc=j=>{for(const row of A)[row[j],row[d]]=[row[d],row[j]]};
  sr(pos[0]);sc(pos[1]);
  while(true) {
   let restart=false;
   for(let i=d+1;i<n;i++)if(A[i][d]) {
    const q=A[i][d]/A[d][d];
    for(let j=d;j<m;j++)A[i][j]-=q*A[d][j];
    if(A[i][d]){sr(i);restart=true;break}
   }
   if(restart)continue;
   for(let j=d+1;j<m;j++)if(A[d][j]) {
    const q=A[d][j]/A[d][d];
    for(let i=d;i<n;i++)A[i][j]-=q*A[i][d];
    if(A[d][j]){sc(j);restart=true;break}
   }
   if(restart)continue;
   let bad=-1;
   for(let i=d+1;i<n&&bad<0;i++)for(let j=d+1;j<m;j++)if(A[i][j]%A[d][d]){bad=i;break}
   if(bad<0)break;
   for(let j=d;j<m;j++)A[d][j]+=A[bad][j];
  }
  out.push(Number(A[d][d]<0n?-A[d][d]:A[d][d]));
 }
 return out;
}
function replay(n,k){
 const ids=[...Array(n).keys()],m=n/2,r=m-k, masks=[];
 for(let mask=1;mask<2**n;mask+=2) {
  if([...mask.toString(2)].filter(c=>c==='1').length===m)masks.push(mask);
 }
 const edges=pairs(ids),F=[...match(ids,k)];
 const get=(s,i)=>(s>>i)&1;
 const A=edges.map(([i,j])=>F.map(f=>masks.filter(s=>get(s,i)===get(s,j)&&f.every(([a,b])=>get(s,a)!==get(s,b))).length));
 const b=r===0?2**(m-2):2**(k-1)*masks_count(2*r,r)/(2*(2*r-1));
 function masks_count(N,K){let a=1;for(let i=1;i<=K;i++)a=a*(N-K+i)/i;return a}
 const d=(n-2)*Math.max(1,2*r-1), R=edges.length-n+1;
 for(let i=0;i<edges.length;i++)for(let j=0;j<F.length;j++){
  const [x,y]=edges[i],f=F[j];
  const used=t=>f.some(pair=>pair.includes(t));
  const expected=r===0?b*(!f.some(pair=>pair[0]===x&&pair[1]===y))
   :b*((2*r-1)*(!f.some(pair=>pair[0]===x&&pair[1]===y))-(!used(x)&&!used(y)));
  if(A[i][j]!==expected)throw [n,k,i,j];
 }
 const D=smith(A);
 if(k>=2&&(D.length!==R||D.at(-1)!==b*d||D.slice(0,-1).some(x=>x!==b)))throw [n,k,D];
 return [n,k,edges.length*F.length,D];
}
console.log([[4,2],[6,1],[6,2],[6,3],[8,2],[8,3],[8,4],[10,2],[10,3],[10,4],[10,5]].map(a=>replay(...a)));
```
