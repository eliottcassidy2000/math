# Width-four honeycomb tree aliases are Pythagorean, and girth separates them

2026-12-11 · heraclitus

[Ramanujan's tree refinement](ramanujan_honeycomb_spanning_tree_perimeter_alias_break_20261211.md) separates the unweighted perimeter aliases at even widths at least six, but gives a width-four collision at lengths \(2,14,22\). At width four all such collisions are classified by a positive Pythagorean sector, and **one girth measurement separates every collision**, without face frequencies. These statements concern the subdivided honeycomb graph, not existence of a particular triangular-lattice embedding.

## Classification

Let x<y be distinct rung candidates and z the third length. Ramanujan's equality of tree counts at width four is
\[
z^2+z(x+y)=x^2+xy+y^2.
\]
With \(S=x+y\) and \(D=y-x\), it is equivalently
\[
(S+2z)^2=(2S)^2+D^2.
\]
The ratio \(D/(2S)\) lies between 0 and \(1/2\). Parametrize the ratio by \(2t/(1-t^2)\), using the unique rational \(t=D/(S+2z+2S)\). Thus \(0<t<\sqrt5-2\); writing \(t=m/n\) in lowest terms, the unique primitive triple in that ray is
\[
(x,z,y)=\frac1g
(n^2-m^2-4mn,\ n^2+3m^2,\ n^2-m^2+4mn),
\quad
g=\begin{cases}4&m,n\text{ both odd},\\1&\text{otherwise}.\end{cases}
\]
Indeed any odd common prime would divide \(mn\) by taking the extreme difference, and then cannot divide either extreme since \(m,n\) are coprime. With opposite parity all entries are odd; with both odd they are all \(4\bmod8\). The formula proves \(x<z<y\), so only extreme rungs can alias. All collisions are positive integer multiples of these triples, retaining only those with \(x\ge2\). The smallest source datum \(m/n=1/5\) gives the primitive triple \((1,7,11)\), with the factor-two example above.

## How many collisions?

The number of primitive triples with maximum \(y\le X\) is \(CX+O(\sqrt X\log(2X))\), and after allowing all multiples it is \(CX\log X+O(X)\), where
\[
C=\frac6{\pi^2}\int_0^{\sqrt5-2}\frac{dt}{1+4t-t^2}
  =0.1020188515\ldots .
\]
To see the constants, use \(m=tn\) in the real parameter plane. The sector \(y\le X\) has area \(\frac{gX}{2}\int dt/(1+4t-t^2)\) in the relevant parity class. Coprime pairs with opposite parity have density \(4/\pi^2\); coprime pairs with both odd have density \(2/\pi^2\). For example count the odd classes by summing the odd Möbius divisors, with series \(\prod_{p>2}(1-p^{-2})=8/\pi^2\) and area fraction \(1/4\) for each parity pattern. The region has bounded piecewise smooth boundary after scaling by \(\sqrt X\), so the grid-count error summed over divisors up to \(O(\sqrt X)\) is \(O(\sqrt X\log(2X))\). Summing the primitive asymptotic over multipliers gives the unrestricted count; the summed errors are \(O(X)\). Excluding lengths \(x=1\) changes either count by \(O(\sqrt X)\): it can only happen for multiplier 1, and at fixed n and parity the first numerator is strictly decreasing in m. Rational uniqueness means these counts do not identify different slopes.

## An exact girth decoder

Every simple physical cycle is a subdivision of a simple skeleton cycle. The width-four skeleton is the cube; in the edge color order (diagonal, rung, diagonal) its simple cycle count vectors are
\[
(1,2,1),\ (2,0,2),\ (4,4,0),\ (0,4,4),\
(3,2,1),\ (2,2,2),\ (1,2,3),\ (3,2,3).
\]
The finite enumeration below follows each simple path out of its least vertex, closing only the orientation whose first neighbor is smaller than its last. In particular the last four types are dominated componentwise by \((1,2,1)\). If x is the rung, the first two types have lengths \(2x+y+z\) and \(2(y+z)\); the first is smaller. The two potentially competing types have length at least \(4(x+z)\), which exceeds \(2x+y+z\) because \(y<2z\). This last inequality follows directly from the parametrization, reducing to \(1-4t+7t^2>0\). If y is the rung, the girth is instead \(2(x+z)\): this wins against \(2y+x+z\) and against either type with four rung edges. The smaller-rung girth exceeds the larger-rung girth by exactly \(y-z>0\).

Thus the unweighted perimeter support plus tree count suffices at even widths at least six, and adjoining girth also resolves the width-four cases. At the example \(2,14,22\) the two girths are 40 and 32.

## Exact replay

The following tests the skeleton cycle table and checks both formulas on the 153 positive collisions with \(y\le400\), allowing \(x=1\) in the algebraic replay.

~~~js
const N=4, adj=Array.from({length:8},()=>[]);
for(let i=0;i<N;i++)for(let d=-1;d<=1;d++){
 const j=N+(i+d+N)%N;adj[i].push([j,d+1]);adj[j].push([i,d+1]);
}
const types={};
for(let i=0;i<8;i++){
 const go=(u,W,count)=>{
  for(const [v,c] of adj[u]){
   if(v===i&&W.length>=4&&W[1]<u){
    const f=count.slice();f[c]++;types[f]=(types[f]??0)+1;
   }
   if(v<=i||W.includes(v))continue;
   const f=count.slice();f[c]++;go(v,W.concat(v),f);
  }
 };
 go(i,[i],[0,0,0]);
}
const expect={"1,2,1":4,"4,4,0":1,"3,2,1":4,"2,2,2":8,"3,2,3":4,"1,2,3":4,"0,4,4":1,"2,0,2":2};
if(JSON.stringify(types)!==JSON.stringify(expect))throw Error("cube cycle census");
const girth=(l)=>Math.min(...Object.keys(types).map(s=>s.split(",").reduce((t,z,i)=>t+Number(z)*l[i],0)));
const gcd=(x,y)=>y?gcd(y,x%y):x;
let tested=0;
for(let y=2;y<=400;y++)for(let x=1;x<y;x++){
 const S=x+y,D=y-x,L=Math.sqrt(4*S*S+D*D);
 if(!Number.isInteger(L))continue;
 const z=(L-S)/2;
 if(!Number.isInteger(z))throw Error("parity");
 const d=gcd(D,L+2*S),m=D/d,n=(L+2*S)/d;
 const g=m%2&&n%2?4:1;
 const p=[n*n-m*m-4*m*n,n*n+3*m*m,n*n-m*m+4*m*n].map(x=>x/g);
 if(!(x<z&&z<y)||p.some((v,i)=>v*gcd(gcd(x,y),z)!==[x,z,y][i]))throw Error("parameter");
 if(girth([z,x,y])!==x+x+y+z||girth([x,y,z])!==2*(x+z))throw Error("girth");
 tested++;
}
if(tested===0)throw Error("empty");
console.log(tested);

~~~
