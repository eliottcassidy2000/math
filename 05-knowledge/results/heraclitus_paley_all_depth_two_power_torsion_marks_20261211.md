# A single arc test per marked stage reads the full rational 2-power ladder

The [fifth-mark Paley test](lagrange_tournament_paley_fifth_mark_eight_torsion_20261211.md) can be iterated at **every** 2-power depth over \(\mathbb F_q\), \(q\equiv3\bmod4\). At each stage in the order-four locus, compute a rational half of the current marked point subject to one square-displacement rule. Either allowed choice has the same halving bit, and one comparison of its \(x\)-coordinate to a fixed original root reads it. This is a marked test; the arithmetic step of finding a half is not claimed to follow from unmarked tournament arcs alone.

## Why the choice works at all depths

Let \(E:y^2=(x-u)(x-v)(x-w)\) be the Legendre curve in its marked frame. Suppose order four exists. Let \(T_u=(u,0)\) be the unique divisible nonzero rational 2-torsion point. Then \(u-v,u-w\) are squares. A rational half \(R\) of a nonzero point \(P\) of 2-power order at least two is not 2-torsion. All four rational halves of a chosen sign of \(P\) are \(R+E[2]\). In the first step, opposite halves have the same \(x\)-coordinate, yielding two distinct marks; in later steps there are four different \(x\)-coordinates. Marking \(x(P)\) instead of its sign is harmless, because the halves of \(-P\) are the negatives with the same coordinates.

For any such \(R\) and \(T_j=(e_j,0)\), the addition law gives
\[
x(R+T_j)-e_j=\frac{(e_j-e_i)(e_j-e_k)}{x(R)-e_j},
\qquad
x(R+T_j)-e_i=(e_j-e_i)\frac{x(R)-e_k}{x(R)-e_j}
\quad(i\ne j).
\]
Here the second formula follows from the first, and the two-root factor in the first comes by using the slope \(y(R)/(x(R)-e_j)\) in the group law. Since the product of the three displacements of \(R\) is a nonzero square, the second formula gives the exact sign change
\[
\chi(x(R+T_j)-e_i)=\chi(e_j-e_i)\chi(x(R)-e_i) \quad(i\ne j).
\]
Translation by \(T_u\) preserves all three square classes, including the \(u\)-class by the first formula. Translation by \(T_v\) or \(T_w\) reverses the \(u\)-class because \(-1\) is nonsquare and \(u-v,u-w\) are squares.

Consequently precisely one \(T_u\)-coset of halves satisfies \(\chi(x(R)-u)=1\). Inside that coset both choices have the same \(\chi(x(R)-v)\). In that coset the product of the three signs is \(+1\), so the \(v\)- and \(w\)-signs agree. By the [Bekker–Zarhin halving criterion](https://arxiv.org/abs/1702.02255), either both halves in this coset can themselves be halved or neither can; the single \(v\)-sign decides. No half outside this coset can be halved. Thus recursively replacing \(P\) by either allowed half whenever the test passes never loses an available higher rung. The first step reduces to the original fifth-mark test, and every later step uses just the same fixed \(u,v\) comparisons.

In the Paley switching-class interpretation, after the \(u\)-displacement rule has selected the mark, the decision is the comparison to \(v\). As before it can be read by the normalized triangle product through infinity, so it is invariant under switching and global converse. The extra marks are field-computed addresses; finding one from only arc queries is a different problem.

## The valuation and the unmarked design condition

Full rational 2-torsion and uniqueness of the divisible nonzero 2-torsion give
\[
E(\mathbb F_q)[2^\infty]\simeq\mathbb Z/2\times\mathbb Z/2^s
\quad(s\ge2)
\]
on the order-four locus. If the last rational point reached by the ladder has order \(2^s\), then the endpoint sign is negative and \(v_2(\#E)=s+1\). Off that locus the valuation is 2. This determines the valuation of the group order, not the full trace or even its odd part after dividing out its 2-power.

For \(r\ge2\), the order-\(2^r\) predicate is equivalent to \(2^{r+1}\mid\#E\) in these fields. It descends from an ordered quadruple to an unordered four-set whenever \(q\equiv-1\bmod2^r\), since quadratic twisting replaces \(N=\#E\) by \(2(q+1)-N\), and any reordering gives an isomorphism or such a twist. The projective group is triply transitive on marks, giving a 3-design whenever the predicate is nonempty. Conversely, if there is a passing parameter and \(q\not\equiv-1\bmod2^r\), swapping 0 and 1 (and sending \(\lambda\) to \(1-\lambda\)) twists by \(-1\) and changes a pass to a fail for the very same four-set. Thus the stated congruence is necessary as well for a nonempty unmarked predicate. This does not give a closed formula for the block parameter at higher depths.

## Exact finite replay

For each nondegenerate Legendre curve in the selected prime fields, independently count points. Then use the duplication formula to enumerate candidate \(x\)-coordinates, verify that the selected coset has constant test sign, and compare every rung to the actual group valuation.

~~~js

const primes=[];for(let q=3;q<=263;q+=4){let p=true;for(let j=2;j*j<=q;j++)if(q%j===0)p=false;if(p)primes.push(q);}
let curves=0,stages=0,top=0;
for(const q of primes){
 const mod=x=>(x%q+q)%q, chi=Array(q).fill(-1),inv=Array(q).fill(0);
 chi[0]=0;for(let x=1;x<q;x++){chi[mod(x*x)]=1;for(let y=1;y<q;y++)if(mod(x*y)===1){inv[x]=y;break;}}
 for(let a=2;a<q;a++){
  curves++;
  const fx=x=>mod(x*(x-1)*(x-a));
  let size=q+1;for(let x=0;x<q;x++)size+=chi[fx(x)];
  let v2=0,d=size;while(d%2===0){d/=2;v2++;}
  const u=chi[mod(1-a)]===1?1:chi[a]===1?a:0,v=0;
  if(u===0){if(v2!==2)throw Error([q,a,size]);continue;}
  const halves=Array.from({length:q},()=>[]);
  for(let x=0;x<q;x++)if(chi[fx(x)]===1){
    const slope2=mod((3*x*x-2*(1+a)*x+a)**2*inv[mod(4*fx(x))]);
    const target=mod(slope2+(1+a)-2*x);
    halves[target].push(x);
  }
  let target=u,j=1;
  for(;;){
    const row=halves[target];
    if(row.length!==(j===1?2:4))throw Error(["halving count",q,a,j,row]);
    const mark=row.filter(x=>chi[mod(x-u)]===1);
    if(mark.length!==row.length/2 || mark.some(x=>chi[mod(x-v)]!==chi[mod(mark[0]-v)]))throw Error(["marked orbit",q,a,j,row]);
    const next=chi[mod(mark[0]-v)]===1;
    stages++;top=Math.max(top,j+1);
    if(next!==(v2>=j+3))throw Error(["branch",q,a,j,size]);
    if(!next){if(v2!==j+2)throw Error(["valuation",q,a,j]);break;}
    target=mark[0];j++;
  }
  if(q%8===7 && (size%16===0)!==((2*(q+1)-size)%16===0))throw Error("four-set bit");
 }
}
if([curves,stages,top].join()!=='3554,5016,7')throw Error('census');

~~~
