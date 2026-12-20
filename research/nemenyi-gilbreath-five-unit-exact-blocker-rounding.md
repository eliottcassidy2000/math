# Exact rounding of the five-unit Gilbreath wheel

**Proved for the first wheel blocker of the recurrent four-gap word.** In the [five-unit blocker setup](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md), let \(q\ge11\) be prime, \(q\equiv1\bmod3\), and let \(p\) be the first odd prime not dividing \(q+8\). Thus \(p\ge5\). Put \(j=(2(q+8))^{-1}\bmod p\), drawn in \([1,p-1]\). For the recurrent four-gap word its four hit positions, on a circumference of \(4p\), can be taken to be
\[
0,\quad -12j+1,\quad 4j-2p,\quad16j-1 \pmod{4p}.
\]

The largest permitted spacing over phases \(j\) (excluding \(16j\equiv1\bmod p\)) is
\[
M(p)=\frac{20p-\delta_{p\bmod7}}7-2\mathbf1_{p=41},
\qquad
(\delta_0,\ldots,\delta_6)=(7,41,5,25,17,9,29).
\]
The forbidden phase is the one forcing \(q=0\bmod p\). Here \(q\ne p\): if \(q\ge11\) and every odd prime below \(q\) divided \(q+8\), their product would exceed \(q+8\). For example, at \(q=11\) the product is 105; on passing from one odd prime \(q\ge11\) to the next it multiplies by \(q\), while the threshold grows by less than a factor of two by Bertrand's postulate.

A pure cyclic substring fitting between consecutive hits has at most \(M(p)-2\) raw half-gaps, hence at most \(M(p)-4\) second-row entries. The earlier collar bound gives at most six off-cycle inputs. Discard at most three initial input gaps to get endpoints greater than \(p\), as in the source proof. This yields the actual-run ceiling \(M(p)+5\) for this five-unit cap, instead of \(20p/7+8\). These are bounds for actual primes; the spacing maximum itself is a one-wheel statement.

## Proof

Without the two one-step shifts of the points, divide by \(4p\) and write \(x=j/p\). The largest normalized spacing outside the two windows \([2/5,9/20]\) and \([11/20,3/5]\) is \(13/20\). This finite computation is exact: the points are \(0,-3x,x-1/2,4x\) modulo one; all coincidences and changes of affine branch are among the multiples of \(1/168\), and the window boundaries are multiples of \(1/20\). A largest gap is the maximum of affine functions between breakpoints and so its maximum on any closed piece is at an endpoint. The common \(1/840\) grid is checked below. Putting the shifts back makes the outside bound at most \(13p/5+2\) in index units.

For \(p\ge127\), inside the left window the gap from 0 to the first of the other hits is larger than every other gap. The points other than 0 are \(8p-12j+1,\ 4j+2p,\ 16j-4p-1\). The middle one here is last in chronological order, and all gaps other than the first are \(<2p\), while the first is \(>2p\). The maximum in this window thus comes from the two integers nearest on either side of \(3p/7+1/14\), the vertex of
\[
\min(8p-12j+1,\ 16j-4p-1).
\]
Inside the right window the point \(4j-2p\) is the first positive hit, and the terminal gap is larger than \(2p\) while all others are smaller. The corresponding tent is
\[
\min(12j-4p-1,\ 12p-16j+1)
\]
with vertex \(4p/7+1/14\). In each case the two rounded vertices fit inside the window for \(p\ge127\). They have \(7j=3p+c\) or \(4p+c\) with \(-6\le c\le7\), so \(16j\equiv1\bmod p\) would imply \(p\mid16c-7\), impossible in that range. Evaluating the four candidate values for \(p\bmod7\) gives the displayed correction table. In particular the winning value is at least \(20p/7-41/7>13p/5+2\), excluding the outside windows. The finite exact enumeration below settles all smaller primes. At 41, the unrestricted best is \(j=18\) with spacing 113, but \(16\cdot18=7\cdot41+1\). The best legal phase is \(j=23\), spacing 111.

## Structural meaning and boundary

The continuous \(5/7\) empty arc is the slope prediction and the mod-7 correction is the discrete placement budget. The \(p=41\) defect comes from losing a named phase, not from rounding that slope. Compare the [older prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e), whose conserved aggregate also does not identify its named visits. More concretely, the recurrent pattern is an additive four-edge trail of period \(4p\); keeping only the unmarked residue counts loses the four chronologically placed hits. The same distinction between a readout’s period and its named placement appears in the [archived clock/cokernel counterexample](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc).

As in the earlier first-blocker construction, each legal phase can be imposed on \(q\) by CRT and Dirichlet while forcing the other finitely many relevant wheel primes to divide \(q+8\). This realizes the optimized **admissible** pure word, not necessarily a consecutive-prime block. The finite collar is not optimized here and the improved ceiling does not prove the unrestricted leading-one conjecture.

## Exact replay

```js
const mod=(x,m)=>(x%m+m)%m;
function gap(A,m){
 A=A.map(x=>mod(x,m)).sort((a,b)=>a-b);
 return Math.max(A[1]-A[0],A[2]-A[1],A[3]-A[2],m+A[0]-A[3]);
}
function G(p,j){return gap([0,-12*j+1,4*j-2*p,16*j-1],4*p)}
function formula(p){return (20*p-[7,41,5,25,17,9,29][p%7])/7-(p===41?2:0)}
let n=0;
for(let p=5;p<2000;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 let v=0;
 for(let j=1;j<p;j++)if(mod(16*j,p)!==1)v=Math.max(v,G(p,j));
 if(v!==formula(p))throw Error('prime '+p);
 n++;
}
let outside=0;
for(let x=0;x<=840;x++){
 if((336<x&&x<378)||(462<x&&x<504))continue;
 outside=Math.max(outside,gap([0,-3*x,x-420,4*x],840));
}
if(outside!==546||G(41,18)!==113||G(41,23)!==111)throw Error('boundary');
console.log(n);
```
