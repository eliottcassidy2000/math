# A common odd frequency charges the base too

The [disjoint-sector hole theorem](slack_seminar_multiarm_quadratic_hole_bound_sharp_20261210.md) concerns the regime without an odd character active on every rail. In the overlapping regime, suppose that at least one odd character is active everywhere on a \(k\)-rail circuit, yet every named unmarked and one-mark weight ledger agrees. Then:

* At least **\(2k+2\)** addresses are missing: an \(h\)-pair on every rail **and an \(h\)-pair on the base**.
* The bound \(2k+2\) is sharp for named comparisons for every \(k\ge4\).
* If there are at most \(2k+3\) holes, the codes are permutation-equivalent. For odd \(k\ge5\), there are genuinely inequivalent examples with \(2k+20\) holes.

Here \(h\ne0\) is the hidden translation, an odd character has \(\chi(h)=-1\), and active means its multiplicity coefficient is nonzero.

## The base response and its equality case

For a fixed character \(\chi\), let \(A_i(\chi)\) be its Fourier coefficient on rail \(i\) and \(B(\chi)\) the coefficient on the base. Use the generating function of signed word weight, whose statistic differs from ordinary weight by an invertible affine change. Write
\[
 P(\chi,t)=e^{tB(\chi)}\prod_i\sinh(tA_i(\chi)).
\]
Summing the free rail signs subject to two opposite product constraints gives, up to a common nonzero scalar, \(P(\chi,t)\) as the contribution to total difference for odd \(\chi\). Other characters do not contribute. A base mark at \(q\) restricts to \(\chi(q)=1\), so once the unmarked difference vanishes, the base mark response is proportional to
\[
 \sum_{\chi\ \mathrm{odd}}\chi(q)P(\chi,t).
\]
This is odd under \(q\mapsto q+h\), and its first term at order \(k\) is nonzero as a function because some character is active everywhere. The leading response must be supported on absent base addresses, charging at least one antipodal pair. Every rail similarly has a nonzero response at order \(k-1\), since the same character remains active on all unmarked rails.

If there are at most \(2k+3\) holes, each response is confined to just one pair, even allowing an extra single hole. Call the rail pairs \(a_i+\langle h\rangle\), and the base pair \(b+\langle h\rangle\). The leading Fourier products satisfy for every odd character, with nonzero constants \(c_i,c_0\),
\[
 \prod_{j\ne i} A_j(\chi)=c_i\chi(a_i),\qquad
 \prod_j A_j(\chi)=c_0\chi(b).
\]
In particular all odd characters are active everywhere. Dividing shows that the odd part of rail \(i\) is supported on \(a_i+b+\langle h\rangle\), and multiplying shows \(\sum_i(a_i+b)=b\) modulo \(\langle h\rangle\). Necessarily \(b\notin\langle h\rangle\), since the odd part cannot be nonzero on the rail's missing pair. The base response at **all** orders is confined to \(b+\langle h\rangle\), so \(P(\chi,t)/\chi(b)\) is independent of the odd character. Since all \(|A_i(\chi)|\) are constant in \(\chi\), this forces \(B(\chi)\) to be constant on the odd sector. The base odd part is therefore supported on \(\{0,h\}\).

Choose a linear form \(\ell\) on \(K\) with \(\ell(h)=0,\ell(b)=1\), and use \(T(q)=q+\ell(q)h\) on the base. It preserves base multiplicities because it fixes \(0,h\) and never moves a point outside its \(h\)-pair. On rail \(i\), use \(q\mapsto T(q)+\ell(a_i+b)h\), preserving every multiplicity since it fixes the pair carrying the odd part and respects all other pairs. The rail translations sum to \(h\), which is exactly the compensation for the target shear. These maps come from a linear equivalence between the two charts: with unabsorbed target coordinates the rail shifts now sum to zero. This also covers an extra single missing site; if its surviving partner is present it must belong to the odd support, which this map fixes.

## Sharp named examples

Choose \(b\notin\langle h\rangle\), and rail addresses \(a_i\) with \(\sum_i a_i=(k-1)b\) modulo \(\langle h\rangle\). Remove the base pair at \(b\) and the pair at \(a_i\) on each rail. Give the base no odd part, and give rail \(i\) a signed pair concentrated at \(a_i+b+\langle h\rangle\), with arbitrary positive even-on-\(h\) backgrounds large enough for positivity. The base response is supported on its missing pair; the unmarked response vanishes since \(\sum_{\chi\ \mathrm{odd}}\chi(b)=0\). For a rail mark, the signed-weight difference has two terms: the odd address transform of \(\cosh(tA_i)\prod_{j\ne i}\sinh(tA_j)\), and the address-independent sum of \(\prod_j\sinh(tA_j)\). The former is supported on the missing pair on that rail, and the latter vanishes by the same odd-character sum at \(b\). Thus this construction really hides every one-mark ledger.

## Genuine overlapping examples for odd \(k\)

Write \(K=\langle h\rangle\oplus Q\). Use \(Q=\mathbb F_2^4\), or larger with the same patch embedded in a 4-space. On its frequency space take a balanced sign function with plus indices
\[
 0,1,2,3,4,6,8,9.
\]
Its unnormalized inverse \(f\), in address order, is
\[
 (0,4,4,0,8,-4,4,0,8,4,-4,0,0,-4,-4,0).
\]
At each rail remove the pair at zero and use the *same* odd part \((-1)^s f(q)\) at address \(sh+q\). On the base remove all ten pairs with \(f(q)\ne0\) and make all other multiplicities even on \(h\). As before use separate multiplicity ranges, distinguishing the \(h\)-pairs within each rail and base, and positive even multiplicities on all actual types. The rail coefficient magnitudes are constant on the odd sector. Since \(k\) is odd, the product of all \(k\) phases is the original balanced sign, and the product excluding any one rail is constant. Thus the base response lives on precisely its ten missing pairs and each rail's odd response on its own missing pair; the address-independent term vanishes by balance. This proves one-mark blindness.

The multiplicity ranges force any permutation equivalence to preserve each rail and its surviving \(h\)-pairs. Differences of same-rail points span \(K\), since a rail contains every pair except the zero pair. So the linear map preserves \(K\) and fixes \(h\) from the difference of the two sites of a surviving pair. Since every quotient address is a sum of two distinct surviving quotient labels, pair preservation forces the induced map on \(Q\) to be the identity, whether or not the surviving base types span. Thus on \(K\) it is \(T(q)=q+\ell(q)h\). The absorbed on-rail compensation is a shift by \(t_i h\). At every point of odd support \(\ell(q)=t_i\) must hold. But that support contains \(1,4,5\) with \(1+4+5=0\), forcing \(t_i=0\). No shifts sum to \(h\). Hence these are genuinely inequivalent. Padding \(Q\) also makes the total holes less than \(|K|\), if one wants the [two-mark moment criterion](slack_seminar_circuit_partial_weighted_first_moment_and_single_mark_exception_20261210.md) as a uniform separator.

### Replay for the genuine \(k=5\) example

```js
const k=5,N=32,h=1;
const f=[0,4,4,0,8,-4,4,0,8,4,-4,0,0,-4,-4,0];
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const v=i=>i<k-1?(1<<i)*N:((1<<(k-1))-1)*N;
const m=(i,q)=>(i>=0&&q<2)||(i<0&&f[q>>1])?0:1000*(i+2)+64*(q>>1)+(i<0?0:2*((q&1)?-1:1)*f[q>>1]);
const pts=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),v:i<0?q:v(i)^q}))).filter(p=>p.n);
const codes=[false,true].map(opp=>Array.from({length:N*(1<<(k-1))},(_,x)=>{
 const bits=pts.map(p=>dot(x&(p.v^(opp&&p.i===k-1?h:0))));
 return {bits,w:bits.reduce((s,b,j)=>s+b*pts[j].n,0)};
}));
const led=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).map(w=>w.w).sort((a,b)=>a-b).join();
const moment=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).reduce((s,w)=>{
 const v=BigInt(w.w);return s+v*(v-1n)*(v-2n)/6n;
},0n);
for(const I of [[],...pts.map((_,j)=>[j])])if(led(codes[0],I)!==led(codes[1],I))throw Error("one mark");
const I=[0,1].map(i=>pts.findIndex(p=>p.i===i&&p.q===(i?6:4)));
const diff=moment(codes[0],I)-moment(codes[1],I);
if(diff!==-1048576n)throw Error('wrong two-mark third moment');
```
