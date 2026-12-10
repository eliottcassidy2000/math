# The nonabelian domino collision transfer sees Frobenius–Schur signs

2026-12-10. The [abelian collision formula](shannon_cayley_domino_collision_fourth_moment_20261210.md) reads the two-torsion of the deck group from mixed orientations. For **ordered outward marks** on a finite group \(G\), the exact replacement is a character transfer: orientation flips read Frobenius–Schur indicators, and dormant separations read inverse squares of dimensions. This works for the physical outward-arc programming model, with reverse marks trivial; it makes no commutative substitution into the general two-sided splice.

Give every site/state one independent uniform element of \(G\); the voltage of a word is the product in site order. For two ordered pairs of distinct words, the collision events are each of probability \(1/N\), \(N=|G|\). Call a site dormant when both pairs use equal states within the pair. Call it aligned active if the two pairs have the same unordered set of two distinct states. A pair of collision events is **aligned** if all its sites are of these kinds. Unaligned events are independent: a site has a mark appearing exactly once in one equation and absent from the other, making that collision test uniform conditional on every other mark.

At an active site the second orientation is either the same or reversed relative to the first. Between successive active sites record whether any dormant site uses **different states across the two pairs**, a split. For an irreducible character \(\chi\) of dimension \(d\), put \(\nu=\mathbb E_{g\in G}\chi(g^2)\), the [Frobenius–Schur indicator](https://www-users.cse.umn.edu/~reiner/ReadingSeminars/McKaySeminar2016/EtingofEtAlRepThy.pdf). The gap multiplier is
\[
\begin{array}{c|cc}
  &\text{no split}&\text{split}\\\hline
\text{same orientation}&1&1/d^2\\
\text{flip}&\nu/d&|\nu|/d^2
\end{array}
\]
and the exact joint collision probability for an aligned pair is
\[
          N^{-2}\sum_{\chi\in\operatorname{Irr}(G)}d_\chi^2
                         \prod_{\text{gaps}}\lambda_\chi.
\]
Initial and terminal dormant sites do not enter the product.

## Proof by two ordered difference processes

If the partial word products in a pair are \(P,Q\), use \(D=P^{-1}Q\). At the next site this changes to \(a^{-1}Db\), where \(a,b\) are the first and second forward marks. For the other pair use \(E\). Normalize its direction at an active site by writing \(\widehat E=E\) in the same orientation and \(E^{-1}\) in the reversed orientation, so that both updates use the same \((a,b)\). Put \(H=D^{-1}\widehat E\). Immediately after such an update, \(D\) is uniform independently of \(H\): \(H\) is conjugated by \(b\), while the fresh \(a\) makes \(D\) uniform after conditioning on \(b\) and the previous state. After the first active site \(H=1\).

A dormant gap with no split conjugates simultaneously. A gap with a split produces independent uniform conjugations in the two processes (the first split suffices, and further common conjugations preserve the joint product-uniform law on the conjugators). Ignoring a final simultaneous conjugation and writing \(T\) for an independent uniform relative conjugator in the split case, the next active site's input has relation
\[
      D^{-1}T^{-1}(DH)^\eta T ,
\]
where \(\eta=+1\) for the same orientation, \(-1\) for a flip, and \(T=1\) if no split.

* With no split and no flip this is \(H\). With no split and a flip, it is conjugate to \(H^{-1}D^{-2}\). Averaging the representation of \(D^{-2}\) gives a scalar \(\nu/d\) by Schur's lemma and its trace.
* With a split, averaging over \(T\) first gives \(\chi(D^{-1})\chi((DH)^\eta)/d\). For \(\eta=+1\), averaging \(D\) leaves \(\chi(H)/d^2\) by orthogonality. For \(\eta=-1\), it leaves \(\chi(H^{-1})/d^2\) if \(\chi\) is self-dual and zero otherwise, again by orthogonality. Self-duality is \(|\nu|=1\).

Flips replace \(\chi(H)\) by \(\chi(H^{-1})\) in these expectations. The multiplier is the same for conjugate characters, and the initial moment is \(d\) for each, so the moments are real and the multipliers simply accumulate. At the last active site, both collisions happen iff the relation before updating is trivial and the new uniform \(D\) is one. Subsequent dormant sites preserve identity. Apply the character expansion of \(1_{H=1}\) to get the stated sum. For an abelian deck all dimensions are one; any flip restricts the sum to order-dividing-two characters, exactly recovering the abelian two-torsion correction.

**Concrete separation.** Dihedral and quaternion groups of order eight have the same irreducible dimensions and five conjugacy classes. A single split without a flip gives joint probability \(5/64\) in each. Two active sites in opposite orientation with no split distinguish them: \(6/64\) for the dihedral group and \(2/64\) for the quaternion group. The two-dimensional character contributes with opposite Frobenius–Schur signs. These opposite orientations are realizable by the two words 01 and 10 with both exterior pins set to lane 2.

## Consequence for random programming

For the ordered collision count \(C\), sum these joint probabilities minus \(N^{-2}\) over aligned ordered pairs of pairs; unaligned terms are zero. Each covariance has absolute value at most \(N^{-1}\). The [same aligned-word transfer](shannon_cayley_domino_collision_fourth_moment_20261210.md) bounds the aligned count by \(O_Q(\lambda_Q^L)\) for \(\lambda_Q<(Q-1)^3\) on \(Q\ge3\) proper lanes. Consequently its bounded-difference-length fourth-moment concentration at \(L=\log_{Q-1}N+O(1)\) extends to **arbitrary finite decks**, simultaneously for all exterior pins, with the same exact mean Pearson discrepancy \((N-1)/W\) for \(W\) legal words. This does not assert full support or cover arbitrarily marked reverse arcs.

## Exact replay

Directly enumerate programs for a cyclic deck, \(S_3\), and the dihedral and quaternion groups of order eight. The replay uses local word patterns (the pair formula itself needs no legality restriction); the opposite two-link witness above is legal with pins.

```js
function dihedral(n){return(x,y)=>(x%n+(x>=n?-1:1)*(y%n)+n)%n+n*((x>=n)^(y>=n));}
const qt=[[0,1,2,3],[1,4,3,6],[2,7,4,1],[3,2,5,4]];
const quat=(x,y)=>qt[x&3][y&3]^((x^y)&4);
const cases=[[3,(a,b)=>(a+b)%3,[[1,1],[1,0],[1,0]]],
 [6,dihedral(3),[[1,1],[1,1],[2,1]]],
 [8,dihedral(4),[[1,1],[1,1],[1,1],[1,1],[2,1]]],
 [8,quat,[[1,1],[1,1],[1,1],[1,1],[2,-1]]]];
const cols={A:[0,1,0,1],B:[0,1,1,0],C:[2,2,2,2],S:[2,2,3,3],N:[0,1,0,0]};
let programs=0,check=0,flips=[];
for(const [n,mul,irr] of cases)for(const p of ["AA","AB","ABA","ACA","ASA","ASB","ABC","ANA","ACB"]){
 const w=[[],[],[],[]];
 let slots=0;
 for(const c of p){
  const id=new Map();
  cols[c].forEach((x,j)=>{if(!id.has(x))id.set(x,slots++);w[j].push(id.get(x));});
 }
 const a=Array(slots).fill(0), vals=Array(4);
 let joint=0,one=0,two=0,tot=n**slots;
 for(let k=0;k<tot;k++){
  let z=k;for(let j=0;j<slots;j++){a[j]=z%n;z=(z/n)|0;}
  for(let j=0;j<4;j++){let x=0;for(const t of w[j])x=mul(x,a[t]);vals[j]=x;}
  const x=vals[0]===vals[1],y=vals[2]===vals[3];one+=x;two+=y;joint+=x&&y;
 }
 let f=0;
 for(const [d,nu] of irr){
  let v=d*d,last=null,s=false;
  for(const c of p){if(c==="S")s=true;else if(c==="A"||c==="B"){
   if(last!==null)v*=s?(c===last?1:Math.abs(nu))/d**2:(c===last?1:nu/d);
   s=false;last=c;
  }}
  f+=v;
 }
 if(p.includes("N"))f=1;
 if(one*n!==tot||two*n!==tot||joint*n*n!==tot*f)throw Error([n,p,joint,f]);
 if(p==="AB")flips.push(f);
 programs+=tot;check++;
}
console.log(check+" exact scenarios; "+programs+" programs; flip numerators "+flips);
```
