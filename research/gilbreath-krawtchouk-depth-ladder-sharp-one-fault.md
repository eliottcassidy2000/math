# A sharp five-depth repair for alternating Gilbreath chambers

The [alternating-row chamber](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) can erase half of a width \(2r+1\) tape. Instead of translating a window along the line, as in the [complementary-bit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1d09fd3927583501dddaa754cff140e1b3798812/abstract-concepts/complementary-bit-windows-repair-a-punctured-apex.md), keep the left endpoint fixed and increase the depth. The [dyadic dilation](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md) works in more general single chambers; this repair is specifically for the common alternating-row family.

Let \(c_{m,j}=[z^j](1-z)^r(1+z)^{m-r}\) with fixed \(r\ge2\) and initial depth \(m\ge2r\). Use one exact polynomial-apex jet per depth, with the same origin across all jets. The tape is strictly increasing and the simultaneous strict chambers have these coefficient rows up to sign. The target is only the original \(m+1\) sites, not the newly appended sites at the deepest end.

**Theorem.** For each target site, any block of three consecutive depth reports contains at least two observations. Five consecutive depth reports suffice to correct one arbitrary whole report, uniformly over the family; four are insufficient even if all jets are supplied in full. Two consecutive exact reports suffice with no faults. Three consecutive reports suffice with one erased report. With \(e\) arbitrary whole reports and \(f\) flagged erasures, \(L\) consecutive depths suffice if \(L-\lceil L/3\rceil\ge 2e+f+1\). No sharpness claim for general \(e,f\).

### Why holes cannot recur after one or two lifts

Write \(u=m-2r\). The logarithmic derivative gives
\[
(j+1)c_{m,j+1}=u c_{m,j}-(m-j+1)c_{m,j-1}.
\]
Thus two adjacent coefficients cannot vanish: propagating backwards would kill \(c_{m,0}=1\). At a hole \(j\) the previous coefficient is nonzero, and
\[
c_{m+1,j}=c_{m,j-1},\qquad
c_{m+2,j}=\left(2+\frac{u}{m-j+2}\right)c_{m,j-1}.
\]
The second identity uses the recurrence at \(j-1\). Both are nonzero since \(u\ge0\). This holds starting at any later depth with the same \(r\). In \(L\) consecutive reports the hole can occur at most \(\lceil L/3\rceil\) times.

A clean jet is the moment list of the signed atomic measure with weight \(c_{m,j}\) (up to overall sign) at site value \(x_j\). A weight-zero site does not occur. The polynomial jet of sufficiently high degree gives the whole weighted support: two candidate measures with at most \(s\) atoms each that agree through moment \(2s-1\) have zero difference by the Vandermonde matrix on their union. Sort the recovered locations to assign them to the known nonzero coefficient addresses. This assignment uses the known family parameter \(r\); it neither assumes the values are labeled in the report nor uses parity alone. Treat malformed reports as arbitrary votes and take the majority at each address.

### Four-depth sharpness

At \(m=2r\) the row is \((1-z^2)^r\). For odd \(j\) the hole recurs three lifts later precisely when
\[
3c_{m,j-1}+c_{m,j-3}=0
\iff 4j=3m+10.
\]
Consequently \(r=7,m=14,j=13\) gives holes at depths 14 and 17 and nowhere else among the four. More generally the same happens for \(r\equiv3\pmod4\) and \(r\ge7\). The simultaneous strict witness gives an open chamber on the finite prefix, so perturbing just that site (and scaling both tapes to integers if desired) changes exactly two of the four full reports. The two exact report vectors have distance two; a received vector taking one changed report from each is one fault away from both. Prefix length four cannot decode uniformly. This does not cover arbitrary nonconsecutive depth choices.

### The two actual seven-prime aliases: square resolves what the next linear report misses

Append the next prime to each block from Ramanujan's note: \(558113\) and \(695509\). The centered offsets become

    (0,12,36,50,66,74,92,96)
    (0,30,36,56,66,80,92,98).

Both new ordinary depth-seven apices still equal 2. In fact, in both cases the right depth-six subwindow has apex zero, with a tie, so we do **not** apply the simultaneous strict theorem to this prime pair. Evaluate the same absolute-difference recursion on \((t+x_i)^2\) and compare polynomial coefficients from highest through lowest degree to choose each eventual absolute sign. The depth-seven square jets are \(4t-740\) and \(4t-1844\), with all eight positions having nonzero stencil coefficients. This is a one-fold centered prime-data recovery of visibility for the pair, not a statement about the prime-2 wall.

```js
const w=(m,r)=>{let a=[1n];for(let k=0;k<m;k++){let s=k<r?-1n:1n;a=Array.from({length:a.length+1},(_,j)=>(a[j]??0n)+s*(a[j-1]??0n));}return a;};
const jet=function jet(x,k){const n=x.length;let row=x.map((u,i)=>({c:x.map((_,j)=>BigInt(i===j)),mom:Array.from({length:k+1},(_,j)=>BigInt(u)**BigInt(j))}));while(row.length>1)row=row.slice(1).map(({c,mom},i)=>{let d=mom.map((v,j)=>v-row[i].mom[j]),v=d.find(v=>v!==0n),s=v===undefined?1n:v>0n?1n:-1n;return {c:c.map((v,j)=>s*(v-row[i].c[j])),mom:d.map(v=>s*v)}});return row[0];};
let seen=0;
for(let m=4;m<=70;m++)for(let r=2;2*r<=m;r++){
 const [a,b,c]=[0,1,2].map(t=>w(m+t,r));
 for(let j=0;j<=m;j++) if(a[j]===0n){
  if(b[j]===0n||c[j]===0n)throw Error('recurrent hole'); seen++;
 }
}
if(seen!==1001||[0,1,2,3].map(t=>w(14+t,7)[13]).join()!=='0,7,14,0')throw Error('sharpness');
const x=[[0,12,36,50,66,74,92,96],[0,30,36,56,66,80,92,98]];
if(x.map(a=>jet(a,2).mom.join()).join(';')!=='0,2,-740;0,2,-1844')throw Error('prime square jets');
```
