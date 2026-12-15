# Correlated Ferrers faults with polynomially moving normals

The [common-normal calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7318093dcc8edd85c58b57213f80fec38936f21/notes/project11-correlated-faults-multi-axis-common-hyperplane.md) holds the collision-axis coefficients constant. Allow them to be polynomials in the base coordinate. Even then the rows cannot choose their normals independently: whole zero rows and hits on the marked graph compete, with a characteristic-dependent transition.

Work over a DVR with uniformizer $\pi$, residue field $\mathbf F_q$, and one lift of each residue. Read on $(x,\pi^a y_1,\dots,\pi^a y_m)$ at precision $a+1$. The polynomial is $P(x)+\sum_i Q_i(x)Y_i$, with all coefficients in the DVR, primitive as a single packet, and $\deg P,\deg Q_i\le e<q$. Weights are nonnegative, and distance is the minimum weighted number of visible sites.

For arbitrary weights let $V_e$ sum the $e$ heaviest whole rows. For residue polynomials $g,c_i$ of degree at most $e$ with at least one nonzero $c_i$, maximize the lost weight on
$$g(x)+\sum_i c_i(x)y_i=0.$$
This is a family of moving hyperplanes, with whole rows where the full tuple vanishes and empty rows where only the normal vanishes. The larger of that maximum and $V_e$ is the exact maximum lost weight. Indeed, if all the $Q_i$ have nonunit coefficients, primitivity makes $P$ primitive and at most $e$ rows can vanish. If some $Q_i$ has a unit coefficient but $P$ is not divisible by $\pi^a$ coefficientwise, a unit Vandermonde shows at most $e$ rows can have $P(x)\equiv0\bmod\pi^a$. Otherwise divide the expression by $\pi^a$ at the lifted sites and reduce, giving exactly the field test. Conversely $V_e$ is attained by a monic product of factors at the selected row lifts and zero normal; any residue family lifts by taking $P=\pi^a\widetilde g$ and $Q_i=\widetilde c_i$.

## Closed form with power-fiber marks

Put $b=e+1$, $D=b(m+1)-1$. Give weight one to every site and extra weight $M\ge0$ at $(x,x^b,x^{2b},\dots,x^{mb})$. For a nonzero normal tuple, the mark equation $g(x)+\sum c_i(x)x^{ib}=0$ is a nonzero polynomial of degree at most $D$, since the coefficient blocks do not overlap. This is the same polynomial root mechanism as in [Reed–Solomon evaluation](https://math.nie.edu.sg/ame/amesms15/download/K3.pdf). At most $e$ whole rows can vanish, and all remaining lost rows contribute at most $q^{m-1}$ sites each.

**If $b\mid(q-1)$ and $D\le q$, the maximum lost weight is exactly**
$$e q^m+(q-e)q^{m-1}+DM.$$
Choose $m$ different nonzero $b$-th-power values and take a monic polynomial $H$ with precisely those $m$ roots. Their pullbacks under $x\mapsto x^b$ give exactly $bm$ residues. Choose $e$ other residues and let $A$ be their product of linear factors. Set $g,c_i$ to $A$ times the coefficients of $H$. Then the normal never vanishes outside the $e$ chosen whole rows, and the marked graph hits precisely $bm+e=D$ rows. The field and row-only upper bounds are both attained or dominated. Subtract from $q^{m+1}+qM$ for the distance.

## Characteristic two: moving between two extremizers

Take $e=1$ and $q$ even. In the one-whole-row branch, all coefficient polynomials have its linear factor in common, and the mark polynomial after dividing consists only of powers of $x^2$. Squaring is bijective in $\mathbf F_q$, so at most $m$ further marks can hit. The resulting loss
$$A=q^m+(q-1)q^{m-1}+(m+1)M$$
is attainable when $q\ge m+1$, by choosing $m$ roots of the residual polynomial in $x^2$ outside the whole row.

For $m=1,\ q\ge4$, the exact loss is $\max\{2q-1+2M,\ q-1+3M\}$. With constant nonzero slope there are at most two mark hits and the loss is at most $q+2M$. With varying slope and no whole row there is one empty row and at most three hits. For attainment take a product of any three distinct linear factors as the mark polynomial. The slope's zero is the sum of the three distinct roots in characteristic two, not a root itself, so this gives exactly one empty row and all three mark hits. The two branches cross at $M=q$.

For **even $m\ge2$ and $q\ge2m+2$**, the exact loss is
$$\max\{A,\ q^m+(2m+1)M\}.$$
The second term is the upper bound when no whole row vanishes. To attain it, choose $m$ disjoint pairs $\{r,r+1\}$ and a singleton $x_0$ outside the pairs. Use their product $F(x)=(x-x_0)V(x^2+x)$ as the mark polynomial, where $V$ has distinct roots. The coefficient of $x^{2m}$ is the sum of all roots, namely $x_0$ since $m$ is even. If all normal polynomials vanished at $t$, the leading coefficient block would force $t=x_0$, and the full mark polynomial would satisfy $F(x)=(x-t)U(x^2)+F(t)$ with $\deg U\le m$. At any root $r$ this implies $(r-t)F'(r)=F(t)$ in characteristic two. For a paired root the derivative is $(r-x_0)V'(r^2+r)\ne0$, whereas $t=x_0$ and $F(t)=0$, a contradiction. Thus there are no empty or whole rows, and all $2m+1$ distinct roots hit. The bonus crossover is $M=(q-1)q^{m-1}/m$. Odd $m>1$ is not covered by this construction; the maximal odd block instead has the following obstruction.

### The maximal odd-block boundary

If $q\ge8$ is even and $m=q/2-1$ (the largest $m$ for which $2m+1\le q$), the all-but-one root set **forces** an empty row. A monic polynomial of degree $q-1$ vanishing everywhere but $t$ is
$(x^q-x)/(x-t)=(x-t)^{q-1}-1.$
This is a constant plus $(x-t)$ times a polynomial in $x^2$ in characteristic two. Thus its whole normal tuple vanishes at $t$, while $F(t)\ne0$; at every other row the normal is nonzero because the leading affine normal coefficient has only one root. Scalar multiples have the same property. Hence the no-whole-row case has loss at most the greater of
$B=(q-1)q^{m-1}+(q-1)M,\qquad C=q^m+(q-2)M.$
The all-but-one construction attains $B$. To attain $C$, omit two residues $u,v$, and double one included root $r$. The leading normal's root $t=u+v+r$ is included, simple, and unequal to $r$. If all normal coefficients vanished there, then $F(t)=0$ would imply $F(x)=(x-t)U(x^2)$, contradicting the other simple roots. So this has no empty or whole rows and hits exactly $q-2$ marks. The total exact loss simplifies to $\max(A,B)$: $C\le B$ when $M\ge q^{m-1}$, and $C\le A$ below that threshold. In particular the generic “no whole row” root bound cannot be attained with every normal nonzero at this maximal odd block. Intermediate odd block sizes remain outside these closed forms.

These results retain the physical marked graph: compare the [square/diagonal chart distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/catalan-mod5-ten-port-projective-obstruction.md), [the knight-wedge role bit](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/gilbreath-marked-wedge-disjoint-triangles-and-knight-shear.md), and the [exact versus noisy Pascal budget](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/concepts/exact-vs-noisy-traces/sparse-pascal-adaptive-lies-and-erasures.md). Here the range of the power map is an actual structural constraint; it is not an extra Smith digit or a missing arithmetic descent datum.

## Exact replay

Enumerates 517,493 nonzero field packets, including $\mathbf F_4$ and $\mathbf F_8$, with six bonus levels. The DVR step is the reduction argument above.

```js
function replay(){
 const fixtures=[[3,1,1,0],[5,2,1,0],[7,2,1,0],[7,1,2,0],[4,1,1,7],[8,1,1,11],[8,2,1,11]];
 let checked=0;
 for(const [q,m,e,field] of fixtures){
  function add(x,y){return field?x^y:(x+y)%q}
  function mul(x,y){if(!field)return x*y%q;let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=field;}return z;}
  let polyRows=Array.from({length:q**(e+1)},(_,u)=>Array.from({length:q},(_,x)=>{
    let z=0,xp=1,v=u;for(let k=0;k<=e;k++){z=add(z,mul(v%q,xp));v=Math.floor(v/q);xp=mul(xp,x);}return z;
  }));
  const marks=Array.from({length:q},(_,x)=>Array.from({length:m},(_,i)=>{
    let z=1;for(let k=0;k<(e+1)*(i+1);k++)z=mul(z,x);return z;
  }));
  const bonus=[0,1,3,8,33,120], best=bonus.map(()=>0),N=q**(e+1);
  for(let id=1;id<N**(m+1);id++){
   let k=id,P=polyRows[k%N];k=Math.floor(k/N);const Q=[];
   for(let i=0;i<m;i++){Q.push(polyRows[k%N]);k=Math.floor(k/N);}
   let base=0,b=0;
   for(let x=0;x<q;x++){
    let y=P[x],nz=false; for(let i=0;i<m;i++){nz||=Q[i][x]!==0;y=add(y,mul(Q[i][x],marks[x][i]));}
    if(nz)base+=q**(m-1);else if(P[x]===0)base+=q**m;
    if(y===0)b++;
   }
   for(let j=0;j<bonus.length;j++)best[j]=Math.max(best[j],base+bonus[j]*b);
   checked++;
  }
  const expect=bonus.map(B=>{
   const C=q**m+(q-1)*q**(m-1);
   if(!field)return e*q**m+(q-e)*q**(m-1)+((e+1)*(m+1)-1)*B;
   if(m===1)return Math.max(C+2*B,q-1+3*B);
   return Math.max(C+(m+1)*B,q**m+(2*m+1)*B);
  });
  if(expect.some((x,i)=>x!==best[i]))throw Error(JSON.stringify({q,m,e,best,expect}));
 }
 return checked;
}
if(replay()!==517493)throw Error('count');
```
