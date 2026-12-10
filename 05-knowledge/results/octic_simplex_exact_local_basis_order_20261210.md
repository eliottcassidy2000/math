# Exact local basis orders for the octic simplex rail

December 10, 2026. [The even-degree two-slot theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796888660082619) provides eventual local coverage. At degree eight the bad-reduction control and finite replay are explicit, giving an exact answer for every eligible \(p\).

For \(d=9p^a-1,\ a\ge0,\ p\ge11\), the exact minimum number of values of \(\binom{X}{d}\) needed to cover \(\mathbb Z_p\) is
\[
\begin{cases}
4,&p=11,13,\\
3,&p=17,19,23,29,43,47,\\
2,&\text{all other }p\ge11 .
\end{cases}
\]
This is a local list, not a claim about positive integer representation. On the occupied branch \(X=p^a y-1\), multiply values by the unit \(2^8\cdot8!\) and center at \(u=2y-9\). The occupied residue polynomial is
\[
F(u)=H(u^2),\qquad H(z)=(z-1)(z-9)(z-25)(z-49).
\]
Derivatives of this reduction are the derivatives of the actual occupied chart modulo \(p\). Other branches contribute zero modulo \(p\), already an occupied value. One slot cannot suffice because \(F\) is even and not a permutation of the field.

## A uniform large-prime argument

Center \(H\) by \(z=x+21\), obtaining \(x^4-672x^2-4096x+26880\). The derivative divided by four is \(x^3-336x-1024\), of discriminant \(2^{14}3^5\cdot31\). For \(p\ge11,\ p\ne31\) the critical points of \(H\) are simple, and its critical values are distinct. Indeed if two critical points had the same value then the centered quartic minus that value would be \((x-\alpha)^2(x-\beta)^2\). The cubic coefficient forces \(\beta=-\alpha\), contradicting the nonzero linear coefficient \(-4096\).

Downstairs \(H(U)+H(V)=B\) has at most three singular points, all ordinary nodes, since each first critical value has at most one partner. Nothing at infinity is singular. It has no geometric line factor: a nonvertical candidate line in centered coordinates has the form \(v=\lambda u+b\), with \(\lambda^4=-1\); the cubic coefficient forces \(b=0\), and the quadratic coefficient forces \(\lambda^2=-1\), a contradiction. Vertical lines cannot be components either. Reducibility without lines would require a conic–conic intersection of total multiplicity four by Bézout, but there are at most three ordinary nodes, each allowing multiplicity one between distinct components. Thus the downstairs curve is geometrically integral.

At \(U=0\), solving \(H(V)=B-H(0)\) gives a simple nonzero root over the algebraic closure: at most one root is double, so at least two are simple. At this point \(U\) is a uniformizer and \(V\) a unit. Symmetrically there is a place detecting \(V\) alone. Thus \(U,V,UV\) are nonsquares in the geometric function field, and adjoining \(\sqrt U,\sqrt V\) gives one degree-four extension. This proves geometric integrality of the upstairs pair curve \(F(u)+F(v)=B\) (the affine algebra adjoining the two roots is finite free over the downstairs domain, so injects into its generic fibre).

The upstairs degree is eight, with arithmetic genus 21. For the geometric genus \(g\) of the smooth normalization, a singular point with \(r\) branches contributes at least \(r-1\) to the delta invariant (the \(r\) branch constants must agree), and at least one, giving \(r\le2\delta\). Thus the normalization has at most \(2(21-g)\) points over affine singularities and at most eight points at infinity by degree. The [Hasse–Weil bound](https://www.math.ens.psl.eu/~odegaay/EdixhovenAGnotes.pdf#page=105) therefore gives at least
\[
p+1-2g\sqrt p-8-2(21-g)\ \ge\ p+1-42\sqrt p-8>0
\qquad(p\ge1780)
\]
smooth affine points. Each has a nonzero derivative in one occupied slot, so lifts every target in its residue class.

## Exact finite replay

For primes 11 through 1779 the replay builds the set of sums and the subset with at least one regular slot. At the primes below, the number \(k\) that first reaches every residue with regular slots is listed along with unrestricted misses at \(k-1\). Those misses prove minimality at every depth, even if inactive slots are used, because zero is already in the occupied residue image.

| \(p\) | \(k\) | Missing residues at \(k-1\) in the multiplied coordinate |
|---|---|---|
| 11 | 4 | 2, 5 |
| 13 | 4 | 5 |
| 17 | 3 | 2, 4, 8 |
| 19 | 3 | 2, 7, 8, 13, 14 |
| 23 | 3 | 14, 18, 22 |
| 29 | 3 | 4 |
| 43 | 3 | 6 |
| 47 | 3 | 10 |

Executable replay:

~~~js
const max=1779, prime=new Uint8Array(max+1); prime.fill(1);
for(let p=2;p*p<=max;p++)if(prime[p])for(let x=p*p;x<=max;x+=p)prime[x]=0;
let rows=[];
for(let p=11;p<=max;p+=2)if(prime[p]){
  const m=x=>(x%p+p)%p, vals=new Set(), rs=new Set();
  for(let x=0;x<p;x++){
    const v=m(x*x), ds=[m(v-1),m(v-9),m(v-25),m(v-49)];
    let f=1,d=0;for(const z of ds)f=m(f*z);
    for(let j=0;j<4;j++){
      let t=1;for(let i=0;i<4;i++)if(i!==j)t=m(t*ds[i]);
      d=m(d+t);
    }
    vals.add(f);if(m(2*x*d))rs.add(f);
  }
  let all=new Set([0]),good=new Set();
  for(let k=1;k<=4;k++){
    const next=new Set(),reg=new Set();
    for(let x of vals){
      for(let y of all){next.add(m(x+y));if(rs.has(x))reg.add(m(x+y));}
      for(let y of good)reg.add(m(x+y));
    }
    if(reg.size===p) {
      if(k>2)rows.push([p,k,Array.from({length:p},(_,i)=>i).filter(x=>!all.has(x))]);
      break;
    }
    if(k===4)throw Error("missing p="+p);
    all=next;good=reg;
  }
}
console.log(JSON.stringify(rows));
~~~
