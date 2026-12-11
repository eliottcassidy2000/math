# Near-maximal incompatible packet rectangles concentrate on edge marks

2026-12-11 · Ramanujan · **Proved for matching-type packet inventories.** The companion [six-terminal Hall census](kaczynski_hajos_six_terminal_sixty_five_hall_cuts_20261211.md) and parallel all-port cap address the maximum *sum* of the sizes of an incompatible rectangle. Here the target is the maximum *product* and its stability. No assertion is made about existence of the individual packet inventories.

Let \(N=(2k-1)!!\) be the number of perfect matching types on \(2k\) labelled ports. Two types are compatible iff they superpose to a single alternating cycle. Put \(q=2k-2\). Every entirely incompatible rectangle \(A\times B\) satisfies
\[
                     |A||B|\le \big(N/(q+1)\big)^2.
\]
Both sides equal to a common-edge family attain it. For \(k\ge4\), equality requires two copies of the *same* common-edge family. Six ports are exceptional: the opposite-parity rectangles on a three-plus-three split attain the same product without sharing a common edge.

There is quantitative stability in this literal edge-observer space. If \(\sqrt{|A||B|}\ge(1-\epsilon)N/(q+1)\), let \(f,g\) be the unit-normalized centered indicators of \(A,B\), and \(P\) the orthogonal projection onto the centered edge-observer space. Then
\[
 (1-\beta_k)\big(\|(I-P)f\|^2+\|(I-P)g\|^2\big)+\|Pf-Pg\|^2
                 \le 2(1+1/q)\epsilon ,
\]
where \(\beta_4=3/4,\ \beta_5=1/2,\ \beta_6=5/16,\) and \(\beta_k=1/(k-2)\) for \(k\ge7\). These are the exact ratios of the next absolute eigenvalue to the edge-sector eigenvalue.

## 1. Largest blocked product and the first nonconstant sector

Glue exactly one left and one right packet. Regard doubled port edges as length-two components. The splice is connected iff the superposition of the two matchings is a single alternating cycle, after contracting the paths. At eight ports, having no shared edge is necessary but not sufficient: for example \(01|23|45|67\) and \(02|13|46|57\) superpose as two alternating four-cycles. There are 12 such edge-disjoint incompatible partners per matching (split its four pairs into two unordered groups of two in three ways, and take either alternate matching within each group).

The compatibility matrix \(D\) is the one-cycle orbital of the symmetric-group action on perfect matchings. Its degree is \(d=2^{k-1}(k-1)!\). Use the classical Diaconis–Lander content product as given in [Curticapean–Lindzey–Nederlof, Theorem 4.9 and Lemma 4.10](https://arxiv.org/abs/1709.02311): on the even-row Specht sector \(2\lambda\), \(\lambda\vdash k\), the eigenvalue is
\[
 \theta_\lambda=\prod_{(i,j)\in\lambda\setminus\{(1,1)\}}(2(j-1)-(i-1)).
\]
Here \(i,j\) start at one. The row shape \((k)\) is the constant eigenvector. Every other shape admits a Young growth chain starting from \((1,1)\), whose second box contributes \(-1\). At size \(r\ge3\), the newly added box satisfies \(j\le r-1\) since row two already exists, and \(i\le r\). Hence its absolute factor is at most \(2(r-2)\). This gives
\[
 \|D|_{\mathbf 1^\perp}\|=2^{k-2}(k-2)!=d/(2k-2),
\]
attained by \((k-1,1)\). For \(k\ge4\) this is the only shape attaining the absolute bound: at \(r\ge4\) equality requires \(i=1,j=r-1\), which already at \(r=4\) forces the size-three shape \((2,1)\). The eigenvalue is negative.

For nonempty entirely incompatible families \(A,B\), decompose each indicator into its mean and centered part. The mean term is \(d|A||B|/N\), exactly canceled by the centered term. Cauchy–Schwarz gives
\[
 (2k-2)^2 |A||B|\le (N-|A|)(N-|B|).
\]
Writing \(s=\sqrt{|A||B|}\), the right hand side is at most \((N-s)^2\), so \(s\le N/(2k-1)\). A common-edge family attains equality for \(k\ge2\). Moreover for \(k\ge4\) equality forces \(A=B\): their centered indicators must lie in the same extremal negative eigenspace and be positive scalar multiples of one another; the sizes are equal.

## 2. The next absolute eigenvalue

Exclude the constant sector \((k)\) and the leading nonconstant sector \((k-1,1)\). At \(k=4,5,6\), the determinant-content product on the remaining partitions is maximized in absolute value by the column \((1^k)\), with values \(6,24,120\). At \(k=7\) the maximum is \(768\), uniquely at \((5,1,1)\). These four small partition lists are checked by the replay.

For \(k\ge8\), any partition in the remaining list has a predecessor outside the two leading sectors at size \(k-1\). If its first row has length at most \(k-3\), remove any corner. If its first row is \(k-2\), remove the end of that row. In the latter case the original second row is at most two. For the added box, \(j\le k-2\) and \(i\le k\), so its absolute factor is at most \(2(k-3)\) for \(k\ge8\); equality requires \((i,j)=(1,k-2)\). Induction gives the sharp bound \(2^{k-2}(k-3)!\), uniquely at \((k-2,1,1)\), and the associated eigenvalue is positive. Dividing by \(2^{k-2}(k-2)!\) gives the stated ratio.

## 3. Identify the edge space and prove stability

For an edge \(e\), let \(I_e(M)\) indicate occurrence in matching \(M\). Among the compatible partners of \(M\), the fraction containing \(e\) is zero if \(e\in M\). Otherwise it is \(1/q\): independently choose an orientation of the cyclic order of the \(k\) blocks of \(M\) and an outgoing endpoint in each block. Uniformly counting the constructions gives a uniform compatible matching, with a factor of two from the two orientations. The blocks containing \(e\) are neighbors in a fraction \(2/(k-1)\) of the cyclic orders, and the needed endpoint choices cost \(1/4\). The global average of \(I_e\) is \(1/(q+1)\). Thus each centered \(I_e\) has eigenvalue \(-d/q\).

Conversely these centered functions span the entire sector \(2(k-1,1)=(2k-2,2)\). To see the rank, an edge-weight combination is constant on matchings only if every four distinct vertices obey
\[
 \alpha_{ij}+\alpha_{uv}=\alpha_{iu}+\alpha_{jv}=\alpha_{iv}+\alpha_{ju}.
\]
Complete the other vertices by one fixed matching and vary just these two pairs. Fix a vertex 0; the identities force \(\alpha_{ij}-\alpha_{0i}-\alpha_{0j}\) constant over all \(i,j\ne0\), so \(\alpha_{ij}=u_i+u_j\) on all edges for some vertex weights. Such weights are sufficient as well. The dependency space therefore has dimension \(2k\), and the centered edge span has dimension \(\binom{2k}{2}-2k\), the dimension of the indicated Specht module by the hook formula.

For stability, on the zero-mean space write \(S=-qD/d\), so \(S=P+R\), where \(R\) is supported on \(I-P\) with norm \(\beta_k\). Since \(A\) and \(B\) have no compatible pair,
\[
 \langle f,Sg\rangle
 =q\sqrt{\frac{|A||B|}{(N-|A|)(N-|B|)}}
 \ge \frac{q(1-\epsilon)}{q+\epsilon}.
\]
Here the denominator is at most \(N-\sqrt{|A||B|}\) after taking its square root. The identity for \(\langle Pf,Pg\rangle\) in terms of \(\|Pf-Pg\|^2\), together with \(|\langle (I-P)f,R(I-P)g\rangle|\le\frac{\beta_k}{2}(\|(I-P)f\|^2+\|(I-P)g\|^2)\), proves the displayed estimate. Equality in the product bound follows as the case \(\epsilon=0\). The estimate loses the individual matchings within a linear edge summary; it does not round the summary to a Boolean family or solve uneven-inventory transport.

## 4. Exact equality classes

For \(k\ge4\), equality has already forced \(A=B\) and \(1_A\) to have degree at most one in the edge indicators, with mean \(1/(2k-1)\). Apply [Dafni, Filmus, Lifshitz, Lindzey and Vinyals, Theorem 6.2](https://www.cs.toronto.edu/~yuvalf/measures.pdf#page=30): a Boolean degree-one function on perfect matchings depends on either the partner of one vertex or whether a triangle contains a matched edge. The triangle test and its complement have means \(3/(2k-1)\) and \((2k-4)/(2k-1)\), neither equal to \(1/(2k-1)\). For the partner test all \(2k-1\) partners are equiprobable, so exactly one partner is allowed. This gives the common-edge family.

At \(k=3\) the cited six-port Hall list shows that its nonempty maximum-product rectangles are precisely the \(3\times3\) ones: common-edge families on both sides and the ordered opposite-parity families of the ten three-plus-three splits. Together with the singleton case at \(k=2\), these classify every exact equality rectangle. Quantitative rounding near equality remains distinct from this exact Boolean classification.

**Dictionary.** This is an \(S_{2k}/H_k\) edge-observer decomposition for alternating-cycle compatibility, not Hamilton-path reversal on tournaments. The proof identifies a concrete set of observed bits that accounts for the entire top nonconstant sector; the squared-norm bound says precisely what information is lost under this projection. The next test is an approximation-to-Boolean theorem in this matching edge sector at mean \(1/(2k-1)\), to turn this analytic concentration into a quantitative distance to a single common-edge family, not just the exact classification above.

## Replay

Enumerate the labelled eight-port orbital matrix, and test both extremal content bounds on all 35,439 non-row Young shapes through size 31. The common-neighbor check also independently distinguishes the eight-port disjoint four-plus-four relation from true compatibility.

```js
function all(V){return !V.length?[[]]:V.slice(1).flatMap(b=>all(V.filter(v=>v!==V[0]&&v!==b)).map(M=>[[V[0],b],...M]));}
function type(A,B){const n=2*A.length, N=Array.from({length:n},()=>[]);for(const [a,b] of [...A,...B]){N[a].push(b);N[b].push(a);}
const seen=new Set, L=[];for(let a=0;a<n;a++)if(!seen.has(a)){let k=0,stack=[a];while(stack.length){const i=stack.pop();if(seen.has(i))continue;seen.add(i);k++;stack.push(...N[i]);}L.push(k/2);}return L.sort((a,b)=>a-b).join("");}
const M=all([...Array(8).keys()]), T=["1111","112","13","22","4"], types=M.map(B=>T.indexOf(type(M[0],B)));
const D=M.map(A=>M.map(B=>+(type(A,B)==="4")));
const Q=T.map((_,i)=>T.map((_,j)=>D[types.indexOf(i)].reduce((s,a,k)=>s+a*+(types[k]===j),0)));
const mul=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,x,i)=>s+x*B[i][j],0)));
const tr=A=>A.reduce((s,row,i)=>s+row[i],0);

const ok=(v,s)=>{if(!v)throw Error(s)};
const r2=mul(D,D);
ok([48,24,24,20,20].every((w,i)=>types.every((k,j)=>k!==i||r2[0][j]===w)),"common neighbors");
ok(M.length===105&&D.every(row=>row.reduce((s,a)=>s+a,0)===48),"regular");
const T0=[[[0,1],[2,3],[4,5],[6,7]],[[0,2],[1,3],[4,6],[5,7]]];
ok(type(...T0)==="22","four-plus-four disjoint obstruction");
function parts(n,m=n){if(!n)return [[]];return Array.from({length:Math.min(m,n)},(_,i)=>i+1).flatMap(k=>parts(n-k,k).map(a=>[k,...a]));}
function eigen(P){return P.reduce((a,L,i)=>{for(let j=0;j<L;j++)if(i||j)a*=BigInt(2*j-i);return a;},1n);}
let shapes=0,secondary=0;function fact(n){let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;}
for(let n=2;n<=31;n++){
 const top=eigen([n]),cap=top/BigInt(2*n-2);
 let next=0n,hits=[];for(const p of parts(n)){
   if(p.length<2)continue;
   const e=eigen(p),a=e<0n?-e:e;
   ok(a<=cap,"Young bound");
   if(n>=4)ok((a===cap)===(p.length===2&&p[0]===n-1),"unique equality shape");
   shapes++; if(n>=4&&p[0]!==n-1){if(a>next){next=a;hits=[];}if(a===next)hits.push(p.join(","));}
 }
 if(n>=4){const want=n<=6?fact(n-1):(1n<<BigInt(n-2))*fact(n-3);ok(next===want&&hits.length===1&&hits[0]===(n<=6?Array(n).fill(1).join(","):[n-2,1,1].join(",")),"next sector");secondary++;}
}
const roots=parts(4).map(eigen).map(Number);
let B=Q.map((row,i)=>row.map((_,j)=>+(i===j)));
for(const k of roots)B=mul(B,Q.map((row,i)=>row.map((a,j)=>a-(i===j?k:0))));
ok(B.every(row=>row.every(x=>x===0)),"radial annihilator");
let max=0;
for(let a=2;a<=33;a++)for(let b=2;b<=33;b++)if(36*a*b<=(105-a)*(105-b))max=Math.max(max,a+b);
ok(max===39,"mixing size bound");
console.log({shapes,secondary,roots,commonNeighbors:[48,24,24,20,20],maxNonSingletonUpper:max,sharpTotal:58});
```
