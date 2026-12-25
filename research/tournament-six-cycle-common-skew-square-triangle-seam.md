# The named six-cycle correction under a common skew square
2026-12-25. Extends [the all-regular J5+3J4 compensation](https://github.com/eliottcassidy2000/each-problem/commit/59c022caf1f285be0286bf61cdd8bae30c01c42d) and [the marked repeat correction](https://github.com/eliottcassidy2000/each-problem/commit/9c96197354c301f337566997725f64660e8d4112). Let A be tournament adjacency, K=A−A^T and J_l(i,j) count directed simple l-cycles containing distinct named i,j. Put W_l(i,j)=Σ_(r=1)^(l−1)(A^r)_ij(A^(l−r))_ji. At l=6 the walk read is not the simple-cycle read.

## Exact named correction by triangle pairs
For a closed walk of length six in a tournament, two equal vertices at distinct cyclic positions must be distance three apart: both intervening closed segments require ≥3 edges. Every nonsimple closed six-walk therefore decomposes into two intersecting directed triangles. An unordered pair of distinct intersecting triangles yields exactly one cyclic walk up to rotation. If they share two vertices, their shared directed edge identifies the two possible anchors as rotations of the same cyclic concatenation. These walks have period six, so rooting at i and marking each occurrence of j gives multiplicity μ_i μ_j, where μ_v=1_{v∈T}+1_{v∈U}. For the identical triangle repeated twice, period is three; root at i is unique and j occurs twice, contributing 2 when both belong to the triangle. Thus
    W6−J6 = 2 J3(i,j) + Σ_(T<U, T∩U≠∅) μ_i μ_j.
This agrees with the earlier general repeat correction and permits exact elimination of part of it using only the named triangle matrix.

Write q_ij=J3(i,j) for i≠j and q_ii=t_i, the number of triangles containing i. Let S_ij=Σ_(a: triangle {i,j,a}) (q_ia+q_ja). Let Q_ij count unordered pairs {a,b} disjoint from {i,j} for which both {i,a,b} and {j,a,b} are directed triangles. For regular boards all t_i=t is fixed by order: for a vertex of outdegree m=(n−1)/2, there are m(m+1)/2 arcs from outshore to inshore. Then the triangle correction simplifies to
    W6−J6 = (2+3t)q_ij + (q²)_ij − 2 q_ij² − 2 S_ij − Q_ij,
where (q²)_ij is the matrix square and q_ij² on the right is the scalar square. 
Proof: same-triangle product terms from distinct pairs contribute Σ_(T containing i,j)(3t−Σ_(edges ab of T)q_ab), by inclusion-exclusion on all other triangles meeting T. Cross product terms count ordered distinct T containing i and U containing j with T∩U≠∅. Inclusion-exclusion over their common sites gives (q²)_ij−Σ_(a<b) t(i;a,b)t(j;a,b), where t(v;a,b) counts triangles containing the named set {v,a,b}. The triple-intersection contribution cancels the excluded identical triangles. The latter sum is q_ij²+S_ij+Q_ij: pairs equal {i,j}, pairs containing one of them, or disjoint pairs. Substituting the same-triangle terms gives the formula. 
*(Note on t: at regular order n=2m+1, count the outshore total outgoing margins m² minus internal arcs m(m−1)/2, with no outgoing arc to the root.)*

## What the named Gram matrix does and does not recover
For regular boards with the same named K², q is exactly shared, so
    ΔJ6=ΔW6+2ΔS+ΔQ.
This is an explicit genuine triangle-pair seam, not a claim that matching autocorrelation determines six-cycles. For fixed offdiagonal pair write k=K_ij, h=(K³)_ij, g=(K⁵)_ij. The skew parts of A^r for r=1..5 are k/2, −k/2, (3k+h)/8, −(k+h)/4, (5k+10h+g)/32. Symmetric parts agree under same named K² since JK=KJ=0. Expanding 2(A¹)_ij(A⁵)_ji symmetrically, the analogous r=2 term, and the r=3 self pairing gives
    ΔW6 = −[42Δ(kh)+2Δ(kg)+Δ(h²)]/64.
Consequently the complete named six-cycle difference splits exactly into the odd-power walk term and the surviving triangle overlap seam. Using ΔJ4=−Δ(kh)/8 also recovers the earlier fourth-cycle compensation as one part of this expression. No simple-six interpretation of a raw matrix power is made.

## Exact physical collision
For circulant masks 34 and 2054 at order27 with the same K², differences (second minus first) at d=1..13 are:
    ΔW6 = [0,0,576,0,0,-888,0,0,0,0,0,312,0]
    2ΔS+ΔQ = [8,-6,-26,-2,-6,40,-2,4,0,0,2,-14,2]
    ΔJ6 = [8,-6,550,-2,-6,-848,-2,4,0,0,2,298,2].
The marked seam creates differences even at distances 1,2,4,5,7,8,11,13 where the entire walk read is identical. This is the requested separation: merely correcting the first odd-power statistic leaves actual cycle incidences missing.

## Exact replay
```js
function j6case(n,mask){let m=(n-1)/2,S=Array.from({length:m},(_,i)=>mask>>i&1?i+1:n-i-1),A=Array.from({length:n},(_,i)=>S.includes(i)?1:0),conv=(a,b)=>Array.from({length:n},(_,i)=>a.reduce((v,x,j)=>v+x*b[(i-j+n)%n],0)),Ap=[null,A];for(let k=2;k<=5;k++)Ap.push(conv(Ap[k-1],A));let K=A.map((x,i)=>i?2*x-1:0),K2=conv(K,K),K3=conv(K2,K),K5=conv(K3,K2),F=(1<<n)-1;let edges=Array.from({length:n},(_,i)=>S.reduce((z,x)=>z|1<<((i+x)%n),0)),tri=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){let u=(edges[a]>>b)&1,v=(edges[b]>>c)&1,w=(edges[c]>>a)&1;if(u===v&&v===w)tri.push((1<<a)|(1<<b)|(1<<c))}
let J6=Array(n).fill(0);function dfs(v,M,l){if(l===6){if(edges[v]&1)for(let x=M&~1;x;){let b=x&-x;x^=b;J6[31-Math.clz32(b)]++}return}let x=edges[v]&~M&F;while(x){let b=x&-x;x^=b;dfs(31-Math.clz32(b),M|b,l+1)}}dfs(0,1,1);
let W=[],C=[],seam=[],pairCov=[];for(let j=1;j<n;j++){let j3=Ap[1][j]*Ap[2][n-j]+Ap[2][j]*Ap[1][n-j];let corr=2*j3;for(let x=0;x<tri.length;x++)for(let y=x+1;y<tri.length;y++)if(tri[x]&tri[y]){let a=(tri[x]&1)+(tri[y]&1),b=((tri[x]>>j)&1)+((tri[y]>>j)&1);corr+=a*b}let w=0;for(let r=1;r<=5;r++)w+=Ap[r][j]*Ap[6-r][n-j];if(w-corr!==J6[j])throw Error("correction mismatch");W.push(w);C.push(corr);
let Q=0,sum=0;function jj(i,k){let d=(k-i+n)%n;return Ap[1][d]*Ap[2][n-d]+Ap[2][d]*Ap[1][n-d]}for(let a=1;a<n;a++)if(a!==j&&tri.includes(1|(1<<j)|(1<<a)))sum+=jj(0,a)+jj(j,a);for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)if(a!==j&&b!==j&&tri.includes(1|(1<<a)|(1<<b))&&tri.includes((1<<j)|(1<<a)|(1<<b)))Q++;seam.push(2*sum+Q);pairCov.push([K[j],K3[j],K5[j]])}
return {K2,J6:J6.slice(1),W,C,seam,pairCov}}
let a=j6case(27,34),b=j6case(27,2054),diff=(a,b)=>b.map((x,i)=>x-a[i]);let d=diff(a.J6,b.J6),t=diff(a.seam,b.seam),w=diff(a.W,b.W);if(a.K2.join()!==b.K2.join())throw Error("K2");for(let i=0;i<26;i++){let [k,h,g]=a.pairCov[i],[l,f,p]=b.pairCov[i];if(w[i]!==-(42*(l*f-k*h)+2*(l*p-k*g)+f*f-h*h)/64||d[i]!==w[i]+t[i])throw Error("identity")}console.log(d.slice(0,13),w.slice(0,13),t.slice(0,13))
```
Archive dictionary: the [named triangle diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) counts only the first intersection moment. The [old cluster-residual failure](https://github.com/eliottcassidy2000/math/commit/679ba14098b7a18f6e243a9a9205b95d57d8165b) already warned that pair agreement does not retain higher named contacts, and the [Steiner fourth-moment Pasch law](https://github.com/eliottcassidy2000/math/commit/b331e5372e2e1d206edc3e8412142d760aa58346) gives a separate explicit intersection correction. Here even complete Gram agreement does not determine S,Q, unlike the fixed q. The next test is to ask for a small marked read determining those two terms independently of odd powers. No global H extremum.
