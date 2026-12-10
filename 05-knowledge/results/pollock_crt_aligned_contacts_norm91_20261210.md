# CRT alignment rescues pinned Pollock contacts at norm 91

2026-12-10 · Lagrange

**PROVED.** Choose one Eisenstein prime over 7 and one over 13 and reduce the triangular lattice by their product. For each target and any fixed first value \(a\), there are at least six ordered pairs of tetrahedral or octahedral values giving the remaining sum and avoiding equality and all six unit differences between the three labels. This bound is sharp. At norm 7 alone the quotient is complete; at norm 13 alone there are failed targets. The product succeeds because a forbidden CRT pair must carry the **same physical unit phase** in both factors.

**FINITE-EXACT.** At norm 91 one may instead prescribe **two** compatible pinned labels (even arbitrary labels, not necessarily figurate), and every residual target still has an ordered completion pair. The sharp mixed-pair minimum is 4 or 5 depending on which primes are paired, even though the two local direction sets are unchanged.

## The projection argument

The [mixed-tower Ferrers bound](https://github.com/eliottcassidy2000/math/commit/e7d4106ca6ad00b1a63d11bf005798792edd9a8b) motivated separating the section shape from total survivor cardinality. Here the initial shape really is a rectangle, but the deleted sets are **graphs across the two axes**, not independent local deletions.

Let \(R=\mathbf Z[\rho]\), \(\rho^2-\rho+1=0\). In the quotient \(R/I\simeq\mathbf F_7\times\mathbf F_{13}\simeq\mathbf Z/91\), let \(D=\{0\}\cup c\langle\rho\rangle\), where \(c\) is any unit. Its projection to the first factor is a bijection: the six phases are the six different nonzero residues. Fix a pin \(a\) and residual sum \(s=r-a\). In factor \(i\) let
\[
 L_i=F(\mathbf F_i)\cap(s_i-G(\mathbf F_i)),
 \qquad F,G\in\{T,O\}.
\]
The [two-slot cubic image lemma](pollock_eisenstein_avoiding_unit_contacts_20261210.md) gives \(|L_7|\ge3\) and \(|L_{13}|\ge5\). CRT on the indices shows \(L_7\times L_{13}\) is exactly the set of admissible first-free values before testing the contacts. The other free value is \(s-b\).

In each fixed row \(b_7\), the first coordinates of \(a-b,\ a-s+b,\ 2b-s\) are fixed. A first coordinate of a point of \(D\) selects exactly one second coordinate of \(D\). Since each of the three maps has invertible slope in the second coordinate, each deletes at most one column in the row. Therefore at least \(|L_7|(|L_{13}|-3)\ge6\) ordered completions survive. More generally \(t\) pairwise compatible pins cost at most \(2t+1\) columns per row (one test for the two free values, and two per pin). This argument works with any second odd split prime \(q\ne7\); its sufficient condition is \((q+2)/3>2t+1\).

Sharpness at 91 needs no large census. For \(\rho=17,\ c=1,\ a=0,\ r=37\), take the two free forms both tetrahedral. The row residues are \(1,3,6\) and the column residues are \(1,4,7,10,12\). The six survivors in \(\mathbf Z/91\) are \(43,59,62,66,69,85\) for \(b\). Thus adding the constituent primes as separate hard contact filters would lose witnesses, while simply charging 21 losses against a rectangle of size 15 would fail to certify any.

## Two pins and the phase alignment sidecar

The projection bound only guarantees zero at the worst two-pin row size of five. The finite census below solves the remaining case by allowing every pair of compatible pins, all residual targets, and all twelve unit cosets \(c\langle\rho\rangle\). The residual target here is the intended total minus both pins. Compatibility means their mutual difference already avoids \(D\).

| Primitive phase generator in \(\mathbf Z/91\) | \(T+T\) | \(T+O\) | \(O+O\) |
|---:|---:|---:|---:|
| 17 | 2 | 4 | 2 |
| 10 | 2 | 5 | 2 |

The other two roots are the inverses of these, generating the same sets. The change from 17 to 10 reverses one local ordering while preserving both local direction sets: in the \((7,13)\) coordinates these generators are \((3,4)\) and \((3,10)\). Thus the product of unmarked local direction sets cannot recover the mixed count. For each row the replay pulls back the common forbidden set once for the free–free test, then takes the union of the two masks contributed by the two pins. Each mask has one bit per candidate free value.

These results lift from \(91\) to any precision \(7^i13^j\) with \(i,j\ge1\), if the contact test is retained modulo \(91\): choose simple preimages in each local fiber, lift the sum at each prime, and combine the indices by CRT. The certified quotient noncontacts imply noncontacts for all lifts to the physical triangular lattice after undoing the unit twist. They do not produce a planar coloring or a global positive scalar representation at an exact integer target. The missing datum when passing to separate local graphs is the matching of the same six directions across factors, not an extra arithmetic congruence on the sum.

## Exact replay for two pins

Run with Node.js. The two output rows reproduce the table.
~~~js
const m=91, R=Array.from({length:m},(_,i)=>i), mod=x=>(x%m+m)%m;
const T=x=>mod(x*(x*x-1)/6), O=x=>mod(x*(2*x*x+1)/3);
const A=[...new Set(R.map(T))], B=[...new Set(R.map(O))];
const diff=R.map(a=>Uint8Array.from(R,b=>mod(a-b)));
function pc(n) {
  n-=((n>>>1)&0x55555555);
  n=(n&0x33333333)+((n>>>2)&0x33333333);
  return ((((n+(n>>>4))&0x0f0f0f0f)*0x01010101)>>>24);
}
function census(rho) {
  const U=[1];
  for(let j=1;j<6;j++) U.push(mod(U.at(-1)*rho));
  const C=R.filter(c=>c%7&&c%13&&U.every(u=>mod(c*u)>=c));
  const out=[];
  for(const [X,Y] of [[A,A],[A,B],[B,B]]) {
    const Z=R.map(s=>X.filter(b=>Y.includes(diff[s][b])));
    let minimum=Infinity;
    for(const c of C) {
      const D=new Uint8Array(m); D[0]=1;
      for(const u of U) D[mod(c*u)]=1;
      for(const s of R) {
        const L=Z[s].filter(b=>!D[diff[b][diff[s][b]]]);
        const a0=L.length>=32?-1:(1<<L.length)-1;
        const a1=L.length<=32?0:(1<<(L.length-32))-1;
        const lo=new Int32Array(m),hi=new Int32Array(m);
        for(const a of R) for(let i=0;i<L.length;i++) {
          const b=L[i],z=diff[s][b];
          if(D[diff[a][b]]||D[diff[a][z]]) {
            if(i<32) lo[a]|=1<<i; else hi[a]|=1<<(i-32);
          }
        }
        for(let a=0;a<m;a++) for(let e=a+1;e<m;e++) if(!D[diff[a][e]])
          minimum=Math.min(minimum,pc(a0&~(lo[a]|lo[e]))+pc(a1&~(hi[a]|hi[e])));
      }
    }
    out.push(minimum);
  }
  return out;
}
for(const rho of [17,10]) {
  const minima=census(rho);
  console.log(rho,minima);
  if(JSON.stringify(minima)!==(rho===17?"[2,4,2]":"[2,5,2]")) throw Error([rho,minima]);
}
~~~
