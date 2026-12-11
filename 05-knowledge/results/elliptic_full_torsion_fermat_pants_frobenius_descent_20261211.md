# The Fermat progression test descends on full elliptic torsion, even with no stable line

The [elliptic pair-of-pants Roth dictionary](https://github.com/eliottcassidy2000/math/commit/0f8e6db5fc817e659f25f5ddbde2f4f9ee0ef0c7) reads the three-term relation $X+Z=2Y$ on a cyclic line. The line need not exist over the base field. The correct Frobenius test on **all** $E[m]$, with $m$ odd and prime to the characteristic, is that Frobenius has **odd order on the whole module**. Over a Fermat prime, a stable line can miss two new possibilities: a nontrivial unipotent clock and a nonsplit norm-one rotation.

The concrete example is $E:y^2=x^3+x+3$ over $\mathbb F_{11}$. There is no Frobenius-stable cyclic line in $E[5]$, but there are **16** Frobenius-invariant skew circulant tournaments on the full 25 points. Two of them attain the optimal single-orientation progression coverage and together detect every marked progression. This is a descent result for the finite Roth read, not a new progression density theorem, not Roth's irrational-approximation theorem, and not an absolute shtuka.

## The full-module obstruction and the larger palette

For a complete translation-invariant chart on a finite odd abelian group $G$, the state on $x\to y$ is a function of $v=y-x\ne0$. Write $\iota$ for the state involution and require $c(-v)=\iota(c(v))$. If $A$ is the Frobenius automorphism of $G$, compatibility requires $c(Av)=c(v)$. On the set of $A$-orbits of $G\setminus\{0\}$, negation therefore pairs some orbits and stabilizes others. If there are $u$ pairs and $s$ stable orbits, there are exactly
$$
                            p^u f^s
$$
compatible charts, where $p$ is the palette size and $f$ its number of self-reversing states. In particular neutral states in the larger palette rescue the forced orbits that a binary skew palette cannot label.

In the binary skew case, odd-order $A$ cannot have $A^j v=-v$, since applying the equality an odd number of times contradicts $v\ne-v$. Conversely, if its order is even, a power $J$ of $A$ is a nonidentity involution. Choose $v$ with $v-Jv\ne0$; that difference is sent to its negative by $J$. Thus the odd-order test is necessary and sufficient over the entire module, without needing a diagonalizable action. The exact least extension degree of the finite base field at which the binary read is allowed is the two-part of $\operatorname{ord}(A)$: passing to degree $d$ replaces $A$ by $A^d$.

## Fermat-prime classification in dimension two

Put $m=\ell$ for a Fermat prime and consider $A\in GL_2(\mathbb F_\ell)$. Since $\ell-1$ is a power of two, an odd-order $A$ must have determinant one. There are exactly three possibilities:

| Frobenius shape | Odd-order condition | Binary skew charts |
|---|---|---:|
| Identity | always | $2^{(\ell^2-1)/2}$ |
| Nonidentity unipotent | eigenvalue one, order $\ell$ | $2^{\ell-1}$ |
| Nonsplit semisimple | eigenvalue of odd order $d>1$ dividing $\ell+1$ | $2^{(\ell^2-1)/(2d)}$ |

Indeed every split eigenvalue of odd order is one, so the split cases give precisely the first two rows. In the nonsplit case the eigenvalues are $z,z^\ell=z^{-1}$, of order dividing $\ell+1$, and oddness gives the table. For the unipotent there are $\ell-1$ fixed nonzero vectors and $\ell-1$ further orbits of length $\ell$; for a nonsplit element every nonzero vector has orbit length $d$ since no smaller nontrivial power fixes one. Negation pairs the orbits in each case. This applies simultaneously to all five known Fermat primes, without any assumption about their completeness.

For reference, with $d_0=(\ell+1)_{\mathrm{odd}}$ the number of admissible matrices in $GL_2(\mathbb F_\ell)$ is
$$
                    \ell^2+\frac{\ell(\ell-1)(d_0-1)}2.
$$
There is one nonidentity unipotent conjugacy class of size $\ell^2-1$, from its centralizer of size $\ell(\ell-1)$. The nonsplit classes are the $(d_0-1)/2$ inverse eigenvalue pairs in the odd norm-one subgroup, each with centralizer $\mathbb F_{\ell^2}^\times$. At $\ell=3$ the nonsplit part is empty.

For the named curve the point count is 18, so Frobenius trace is $-6$; the [elliptic Frobenius characteristic equation on torsion](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=159) gives $X^2+X+1$ on $E[5]$. It is irreducible over $\mathbb F_5$ with roots of order three. This proves the absence of a stable line, and the nonsplit row gives $2^{24/6}=16$ charts.

## The Fermat doubling read survives taking Frobenius orbits

Let the full torsion modulus be any Fermat number $M=2^{2^j}+1$, possibly composite, and let its Frobenius $A$ have odd order. Put $L=2^j$. On any nonzero $v$, doubling has order $2L$, since $2^L v=-v\ne v$ and $2L$ is a power of two. The order stays **exactly** $2L$ after passing to $A$-orbits: if $2^k v=A^i v$, raise the commuting maps to the odd order of $A$; this forces $2^k$ already to fix $v$. Thus the halfway orbit is the negative orbit, not the same orbit.

In the pair-of-pants relation the three boundaries have labels $X,Z,-2Y$; extension is equivalent to $X+Z=2Y$ in the torsion group. For a marked nontrivial progression its orientation test uses the two signs on $v$ and $2v$; it is a directed cycle exactly when they are opposite. For $j\ge1$, each doubling orbit has even half length $L$ and the sign at the opposite orbit must negate. Perfect alternation across that half would return the same sign, so at least one step per half fails. Pick exactly one failure per half, at the corresponding position, to obtain the optimal fraction $1-1/L$ of marked progression steps. Pick disjoint failure positions for a second chart and their union detects all of them. For $j=0$ a single chart detects them all. Working directly on Frobenius orbits makes both charts invariant; no stable cyclic line or extra finite-field extension is needed in the odd-order case.

## Replay

The replay exhausts 78,864 invertible matrices at the Fermat primes 3, 5 and 17, using actual vector orbits and negation. It checks the three classes and their orbit counts, then counts points on the named example.

```js
let checked=0,summary=[];
for(const l of [3,5,17]){
  const mod=x=>(x%l+l)%l;
  let d0=l+1;while(!(d0&1))d0/=2;
  let identity=0,unipotent=0,nonsplit=0;
  for(let a=0;a<l;a++)for(let b=0;b<l;b++)for(let c=0;c<l;c++)for(let d=0;d<l;d++){
    const det=mod(a*d-b*c);if(!det)continue;
    const ax=v=>mod(a*(v%l)+b*Math.floor(v/l))
                  +l*mod(c*(v%l)+d*Math.floor(v/l));
    const minus=v=>mod(-(v%l))+l*mod(-Math.floor(v/l));
    const ids=new Int16Array(l*l);let orbits=0,bad=false;
    for(let j=1;j<l*l;j++)if(!ids[j]){
      orbits++;let v=j;
      do{ids[v]=orbits;v=ax(v)}while(!ids[v]);
    }
    for(let j=1;j<l*l;j++)if(ids[j]===ids[minus(j)]){bad=true;break}
    if(!bad){
      if(det!==1)throw Error("determinant");
      const t=mod(a+d);
      if(a===1&&b===0&&c===0&&d===1){identity++;if(orbits!==l*l-1)throw Error("identity");}
      else if(t===2){unipotent++;if(orbits!==2*(l-1))throw Error("unipotent");}
      else {
        nonsplit++;
        const ord=(l*l-1)/orbits;
        if(!Number.isInteger(ord)||d0%ord)throw Error("nonsplit");
        for(let x=0;x<l;x++)if(mod(x*x-t*x+1)===0)throw Error("split");
      }
    }
    checked++;
  }
  if(identity!==1||unipotent!==l*l-1||nonsplit!==l*(l-1)*(d0-1)/2)
    throw Error("class count");
  summary.push({l,identity,unipotent,nonsplit});
}
const q=11;
let points=1;
for(let x=0;x<q;x++)for(let y=0;y<q;y++)
  if((y*y-x*x*x-x-3)%q===0)points++;
if(points!==18||Array.from({length:5},(_,x)=>x).some(x=>(x*x+x+1)%5===0))
 throw Error("elliptic example");
console.log({checked,summary,points});
```
