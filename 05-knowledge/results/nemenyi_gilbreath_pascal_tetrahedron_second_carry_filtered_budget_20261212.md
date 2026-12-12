# A minimal first carry of the dyadic Pascal tetrahedron costs two more marks at the second carry

**Filtered exact budget.** For the irreducible four-mark Pascal circuit dilated by \(q=2^j\ge4\), require that exactly two correction marks be \(2\bmod4\), the minimum at the first carry. Then modulo eight it needs exactly **two further marks of weight four**. All original four weights may be arbitrary odd residues. At scale \(q=2\) the first two corrections alone can already lift modulo eight. We do not exclude a different modulo-eight lift using three marks all \(2\bmod4\); the optimality here is for the filtered requirement. This is a linear-ledger theorem, not about which marks the prime triangle realizes.

Use the [triangle and tetrahedron classification](./nemenyi_gilbreath_borrow_ledger_triangle_tetrahedron_circuits_20261212.md) and [first-carry obstruction](./nemenyi_gilbreath_pascal_circuits_first_integral_carry_20261212.md). Write \(Y=1+X\), \(v=X^{q/4}\), \(u=v^2\), \(z=u^2\), \(s=1+u\), and \(A(z)=1+z+z^2\). The four binary sites are \(1,z^3,Y^{3q},zY^q\).

## The first-carry minimizers sit on a coarser lattice

Modulo four, after division by two the invariant residue-\(q/2\) component of the four marks is \(u A(z)\). Modulo two the two level-one correction atoms therefore have sum \(uA(z)+R(z)\) for some coarse residue \(R(z)\). This sum is not an \(S\)-unit (a monomial in \(X,Y\) allowing integer exponents). Indeed an \(S\)-unit supported on residue classes \(0,q/2\bmod q\) contributes a single coarse \(S\)-unit to its residue-\(q/2\) component, while \(A\) has roots away from zero and one. This is the low-digit argument of the first-carry note.

A two-term observation now forces both atoms onto the \(q/2\) lattice. If the sum of two distinct \(S\)-units is a square but not an \(S\)-unit, then both individual atoms are squares. The derivative of \(X^aY^b\), if nonzero, is the square monomial obtained by subtracting the odd bit of each exponent; when both are odd the extra factor is \(X+Y=1\). If two nonzero derivatives agree, the two atoms are a common square times two different members of \(X,Y,XY\). Their sum is then a single \(S\)-unit, by \(X+Y=1\). This contradiction proves the observation. Iterate the square-root argument because our sum lies in \(\mathbb F_2(X^{q/2})\) and no Frobenius root of a nonunit is a unit. Thus both normalized atoms are \(U=u^a s^b\), \(V=u^c s^d\) over \(\mathbb F_2(u)\).

## Why zero or one further weight-four mark cannot work

For \(q\ge4\),
\[
 Y^q\equiv1+z+6u+4v(1+u)\pmod8,\qquad
 Y^{q/2}\equiv1+u+2v\pmod4 .
\]
The first identity follows by squaring the second. Using the primitive coefficients \((-1,-1,1,-3)\) on the four sites, the quarter-lattice part of the resulting defect is \(4v\,sA(z)\): expand the cubic in \(Y^q-(1+z)\), noting that its square contributes only in the coarse class. Changing the original odd coefficients does not affect this quarter part. The weight-two atoms, using the second binomial identity, contribute to that same part by
\[
 4v\,\frac{(b\bmod2) U+(d\bmod2)V}{s}.
\]
Changing their weights from 2 to 6 also leaves this part unchanged. Thus the residue-\(q/4\) coefficient after division by four is
\[
 G=sA(z)+\frac{(b\bmod2)U+(d\bmod2)V}{s}.
\]
With only one extra weight-four mark available, \(G\) must be zero or a single \(S\)-unit in \(u,s\). Indeed the other residues off the \(q/2\) lattice are zero, so the low-digit observation now applied with modulus \(q/2\) gives the same restriction. We rule out both possibilities.

* If \(b,d\) are even, \(G=sA(z)\) is nonzero and not a unit.
* If both are odd, \(sG=1+z^3+U+V=uA(z)+R'(z)\). As above the nonunit odd-residue component rules out a single \(S\)-unit, as well as zero.
* If exactly one is odd, call it \(b\). Then \(sG=1+u^6+U\). It cannot be zero since \(1+u^6\) is not an \(S\)-unit. If it were an \(S\)-unit, there would be a four-mark relation containing \(1,u^6\) and an atom \(U\) with odd \(s\)-exponent. Such a quartet is impossible by the earlier classification, as follows. For an unsplit quartet the two marked points \((0,0),(6,0)\) must be the horizontal extremes of the exceptional pattern, forcing dilation 2 and giving even second coordinates on the other two marks. For a split quartet the two fixed marks cannot pair together (their sum is not an \(S\)-unit). They must reach the shared mark by two dyadic triangle edges. These edges must both be horizontal: if nonhorizontal their vertical increments cancel with equal dyadic scale, and the horizontal displacement is zero or a signed power of two, not 6. The two horizontal dyadic lengths whose signed sum is 6 are both even. The other triangle vertices therefore again have even second coordinates. This contradicts odd \(b\).

This proof permits Laurent atoms and so does not require the correction locations to stay inside the original box.

## Matching lift

At every scale \(q\ge4\), retain the original atom weights \(3,1,5,1\) in order \(1,z^3,Y^{3q},zY^q\). Add weight two in positions
\[
 (q/2,5q/2),\qquad (q,q/2),
\]
and weight four in positions
\[
 (q/4,9q/4),\qquad (7q/4,0).
\]
Substituting \(Y^q=1+v^4+6v^2+4v+4v^3\) modulo eight, \(Y^{q/2}=1+v^2+2v\) modulo four, and \(Y^{q/4}=1+v\) modulo two makes the resulting polynomial in \(v\) zero modulo eight. The finite polynomial identity is also checked directly in the replay. At \(q=2\), original weights \(7,7,1,1\) and the corrections \(2XY^4,6X^3\) give zero modulo eight.

The transverse defect [at the first prime-power lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797064398350739) does not by itself count this second carry: the two-atom root argument and the unsplit-versus-split quartet classification are needed to exclude a single further mark.

## Exact replay


```js
function bin(a,b,m){
 let arr=[1];for(let j=0;j<b;j++){const r=Array(arr.length+1).fill(0);for(let i=0;i<arr.length;i++){r[i]=(r[i]+arr[i])%m;r[i+1]=(r[i+1]+arr[i])%m;}arr=r;}
 return Array(a).fill(0).concat(arr);
}
const mask=(v,p)=>v.reduce((u,x,i)=>((x>>p)&1)?u|(1n<<BigInt(i)):u,0n);
const add=(terms,L)=>Array.from({length:L},(_,i)=>(terms.reduce((s,[c,v])=>s+c*(v[i]||0),0)+800)%8);

const first=[[0,0,7],[6,0,7],[0,6,1],[2,2,1],[1,4,2],[3,0,6]];
if(add(first.map(([x,y,c])=>[c,bin(x,y,8)]),7).some(Boolean))throw Error("q=2");
let checks=0;
for(let q=4;q<=256;q*=2){
 const w=q/2,v=q/4;
 const M=[[0,0,3],[3*q,0,1],[0,3*q,5],[q,q,1],
          [w,5*w,2],[q,w,2],[v,9*v,4],[7*v,0,4]];
 if(add(M.map(([x,y,c])=>[c,bin(x,y,8)]),3*q+1).some(Boolean))throw Error("second carry "+q);
 checks++;
}
console.log({checks,halfScale:true});
```
