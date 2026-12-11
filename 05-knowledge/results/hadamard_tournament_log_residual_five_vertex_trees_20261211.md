# Three five-vertex trees give the first log-Hamiltonian variance beyond score squares

December 11, 2026. For a uniform labeled tournament put \(\mu=n!/2^{n-1}\), \(L=\log(H/\mu)\), and let \(Q\) be the degree-two term of \(Y=H/\mu-1\) in the [even path-forest Walsh ledger](https://github.com/eliottcassidy2000/math/commit/d5dbf05fd2d3d6592c09d3072971293c743aea09). The [log cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796957937718679) leaves an \(O(n^{-3})\) mean-square residual after the score-square term. The sharp leading constants are
\[
 \operatorname{Var}(L-Q)=24n^{-3}+O(n^{-7/2}),\qquad
 \min_{a,b\in\mathbb R}\mathbb E(L-a-bQ)^2=16n^{-3}+O(n^{-7/2}).
\]
The second expression is for affine predictors in \(Q\), not all nonlinear functions of \(Q\), and does not estimate the largest exact Hamilton atom.

## 1. The cubic log correction has no term of the critical size

Let \(R_j\) be the degree-\(j\) Walsh term of \(Y\). The degree norms in the [full-series argument](tournament_hamilton_walsh_stein_sharp_normal_rate_20261211.md), with fixed-moment hypercontractivity, give \(\|R_{\ge 8}\|_{L^p}=O(n^{-2})\); similarly the individual scales of \(Q,R_4,R_6\) are \(n^{-1/2},n^{-1},n^{-3/2}\). Taylor-expand on \(|Y|\le1/2\). The complement is negligible in \(L^2\) by a sufficiently large fixed moment of \(Y\), since \(1\le H\le n!\). Thus
\[
 L=Q+(R_4-\tfrac12Q^2)+(R_6-QR_4+\tfrac13Q^3)+O_{L^2}(n^{-2}).
\]
We can replace \(R_4\) in the cubic bracket by \(\frac12(Q^2-\mathbb E Q^2)\) with \(L^2\) error \(O(n^{-2})\), by the disjoint-wedge comparison in fixed \(L^4\). It suffices to inspect \(R_6-\frac16Q^3+\frac12(\mathbb E Q^2)Q\).

* In Walsh degree six, the only nine-vertex monomials are three disjoint wedges. The coefficients of \(R_6\) and \(Q^3/6\) agree to \(O(n^{-7})\) on them; on at most eight vertices there are \(O(n^8)\) monomials of coefficient \(O(n^{-6})\). These errors are \(O_{L^2}(n^{-2})\).
* In degree two, the two identical wedge factors contribute \(3(\mathbb E Q^2)Q\) to \(Q^3\), apart from the negligible triple-identical overcount. For three distinct wedge factors leaving two arcs, the lost arcs connect the wedge factors, so the union is connected with at most four distinct arcs and five vertices. Given the two surviving arcs, there are at most two extra labels if they are adjacent, or one if disjoint. The corresponding coefficients are \(O(n^{-4})\) or \(O(n^{-5})\), and give \(o_{L^2}(n^{-2})\).
* In degree four, one repeated arc may be lost. It can have at most one free vertex, and only when the two retained arcs incident to it share a vertex. There are then at most six surviving labels, with coefficient \(O(n^{-5})\). If no label is free, at most seven labels survive and coefficients are \(O(n^{-6})\). The alternative of one triply repeated arc introduces no free label. Thus the total norm here is \(O(n^{-2})\).
* The constant can be dropped when measuring centered fluctuations.

Consequently \(L-\mathbb E L=Q+(R_4-\frac12 Q^2)_{\rm centered}+O_{L^2}(n^{-2})\).

## 2. One score term and exactly three tree types remain

Write \(d_j=(n)_j\) and let \(C=B^TB-2I\), where \(B\) is signed vertex-edge incidence. Each unordered adjacent arc pair \(ef\) has \(Q\)-coefficient \(-2C_{ef}/d_2\). The degree-two coefficient of \(-Q^2/2\) is \(-4(C^2)_{ef}/d_2^2\); \(C^2=(n-4)C+(2n-4)I\). Thus the degree-two correction is exactly \(2(n-4)Q/d_2\), and its variance contributes \(8n^{-3}+O(n^{-4})\).

In degree four, two vertex-disjoint wedges cancel to \(O(n^{-5})\), contributing only \(O(n^{-4})\) variance; all at-most-four-vertex monomials also contribute \(O(n^{-4})\). What remain are exactly the following trees on five vertices. The table gives the leading absolute coefficient times \(n^4\), with the multiplicity divisor relative to \((n)_5\):

| Shape | Coefficient | Divisor | Variance constant |
|---|---:|---:|---:|
| Four-edge path | 2 | 2 | 2 |
| Three-armed tree with one extended arm | 4 | 2 | 8 |
| Four-leaf star | 12 | 24 | 6 |

For the path, \(R_4\) has one path-forest coefficient of magnitude \(2/d_4\); the one decomposition into two wedges contributes \(4/d_2^2\) with the same sign, so the residual has leading magnitude 2. The extended-arm tree has one wedge decomposition and no path-forest coefficient. The star has three wedge decompositions, all with the same sign. Walsh orthogonality adds the displayed variance constants, giving 16. Centering and subtracting \(Q\) leaves this plus the score-direction 8; allowing a free affine coefficient removes the score-direction term. The \(O_{L^2}(n^{-2})\) error in Section 1 changes either resulting variance by \(O(n^{-7/2})\).

This locates the first information beyond the score squares on a *shared vertex*: two disjoint wedges cancel in the logarithm, while the path, branch and star record three distinct ways in which the two wedges touch.

## Coefficient replay

~~~js

function test(n){
 const em=Array.from({length:n},()=>Array(n));
 let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)em[i][j]=em[j][i]=1n<<BigInt(t++);
 let Q=new Map(),R=new Map(),S=new Map();
 function add(M,k,x){M.set(k,(M.get(k)??0)+x);}
 for(let j=0;j<n;j++)for(let i=0;i<n;i++)for(let k=i+1;k<n;k++)if(i!==j&&k!==j)
  add(Q,em[i][j]|em[j][k],-2*Math.sign(i-j)*Math.sign(k-j));
 const p=[];
 function path(){if(p.length===5){
  if(p[0]>p[4])return;let k=0n,s=2;for(let j=1;j<5;j++){k|=em[p[j-1]][p[j]];s*=Math.sign(p[j]-p[j-1]);}add(R,k,s);return;}
  for(let i=0;i<n;i++)if(!p.includes(i)){p.push(i);path();p.pop();}
 }
 path();
 const arr=[...Q];for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++)add(S,arr[i][0]^arr[j][0],arr[i][1]*arr[j][1]);
 const falling=(k)=>Array.from({length:k},(_,i)=>n-i).reduce((a,b)=>a*b,1);
 const d2=falling(2),d4=falling(4),ct={star:0,T:0,path:0};
 for(const [k,s] of Q)if(-S.get(k)!==2*(n-4)*s)throw Error("quadratic");
 for(const [k,s] of S){
  const d=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(k&em[i][j]){d[i]++;d[j]++;}
  const z=d.filter(x=>x>0).sort((a,b)=>a-b);
  if(z.length!==5||z.reduce((a,b)=>a+b,0)!==8)continue;
  const shape=z.at(-1)===4?"star":z.at(-1)===3?"T":"path";ct[shape]++;
  if(Math.abs(s)!==({star:12,T:4,path:4}[shape]))throw Error("shape");
  if(shape==="path"){
    if(R.get(k)*2!==s)throw Error("sign");
    if(Math.abs((R.get(k)??0)*d2*d2-s*d4)!==Math.abs(2*d2*d2-4*d4))throw Error("scaled");
  }else if(R.has(k))throw Error("not a path");
 }
 if(ct.star!==falling(5)/24||ct.T!==falling(5)/2||ct.path!==falling(5)/2)throw Error(JSON.stringify(ct));
 return ct;
}
console.log([test(5),test(6),test(7),test(8)]);

~~~
