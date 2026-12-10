# Partial circuit gluing: the first informative weight moment and the one-mark exception

The [completion theorem](slack_seminar_near_critical_marks_complete_to_circuit_shear_20261210.md) puts a partially observed nonextendable dictionary into a circuit chart. [Euler's weighted test](https://app.slack.com/archives/C0CR5PHT4LR/p1796865341155799) reads a shear from the odd Fourier modes present across its rails. The following identifies the first useful weight moment with \(b\) marks, extends the weighted test to incomplete rails for \(b\ge2\), and exhibits an exact one-mark failure on a near-critical support.

Use \(k=d+1\) circuit rails with representatives summing to zero, common binary subspace \(K\), and residual translation \(h\ne0\) on the last rail. Let \(m_i(q)\) be the site multiplicity at address \(q\) on rail \(i\), zero if missing, and let \(A_i(\chi)=\sum_q m_i(q)\chi(q)\). All marks compare the same coordinate names.

## 1. The joint mark–moment frontier

Write \(M_b^{(s)}(I)\) for the binomial moment \(\sum_{u:u|_I=0}\binom{|u|}{s}\) when \(I\) has \(b\) marks. For any \(b+s<k\), the moment is identical in the two charts. At \(b+s=k\), the difference is zero unless the marks occur on distinct rails. In that case, if \(x\) is the sum of their addresses and
\[
 F=\mathop{*}_{i\ \mathrm{unmarked}}m_i
\]
is the ordinary convolution on \(K\), the exact difference (unsheared minus sheared) is
\[
 (-1)^s\,2^{r-k}\,[F(x)-F(x+h)],
\]
where \(r\) is the generator rank.

To prove this, write \(\binom{|u|}{s}\) as the number of unordered \(s\)-subsets of its active sites, then impose activity by inclusion-exclusion on joint zero readings. With fewer than \(k\) named sites no contribution can see the shear. For exactly \(k\), the only possible effect comes from a transversal, one site on each rail: any relation changed by the shear must contain the last rail an odd number of times, hence all circuit rails an odd number of times. Proper subsets of a transversal are independent. Its rank is \(k-1\) when its address sum is zero in the first chart, zero relative to \(h\) in the second, and \(k\) otherwise. The difference in zero counts is thus \(2^{r-k}\) times the difference of the two corresponding tests. All earlier inclusion-exclusion terms cancel, and multiplicity-weighted summation over unmarked rails gives the convolution.

## 2. Exact weighted test from two marks onward

Assume any two rail supports have sizes adding to more than |K|. It is enough that the **total** number of holes across all rails is less than |K|; no individual half-density requirement is needed. For \(2\le b\le k-1\), the following are equivalent:

1. Some named \(b\)-mark weight ledger distinguishes the charts.
2. Some character with \(\chi(h)=-1\) has at most \(b\) zero coefficients \(A_i(\chi)\).
3. Some \(b\)-mark moment of order \(k-b\) distinguishes the charts.

For sufficiency select \(b\) distinct marked rails covering all zero coefficients of such a character. The Fourier transform of \(F(x)-F(x+h)\) is \((1-\chi(h))\prod_{i\ \mathrm{unmarked}} A_i(\chi)\), so it is nonzero somewhere. Two chosen marked rails can supply any desired sum of addresses, since their support sizes add to more than \(|K|\); fix arbitrary addresses in the other marked rails first. This realizes a nonzero moment in the formula above. For necessity, fix a character \(\chi\) in the linear functional defining a word. If \(\chi(h)=1\), nothing changes. Otherwise the shear changes the product constraint on the \(k\) signs for the \(k\) rail representatives. If there are more than \(b\) zero coefficients then some unmarked rail has zero coefficient; flipping its sign pairs the two constraints without changing the weight or the marks. This is true even with holes and even if a mark budget was spent on the base subspace or on repeat rail types.

In particular, at depth \(k-1\), the **first moment alone** reads any \(h\)-asymmetry of any rail, including in partially observed supports. Mark all other rails so their addresses sum to a point of asymmetry on the unmarked rail. This reads the difference of just two multiplicities, with the explicit factor \(-2^{r-k}\). If this never distinguishes, every rail is \(h\)-invariant and the shear can be implemented by a coordinate permutation.

## 3. One mark is genuinely different when a rail has holes

Let \(k=4\), \(K=\mathbb F_2^3\), \(h=1\), and use constant base multiplicity \(4\). On rail zero put multiplicity \(8\) except at addresses \(0,1\), where it is zero. On each of the three full rails put \(8+2(\mathbf1_{q=0}-\mathbf1_{q=h})\). Thus only two of the forty possible types (including zero) are absent and all actual multiplicities are even.

For every odd character on \(h\), exactly one coefficient vanishes, namely on rail zero, and the three other coefficients are all \(4\). Nevertheless every one-mark ledger agrees. If rail zero is not marked, its zero coefficient supplies the sign-pairing just explained. A mark there at available address \(q\) forces its rail sign to \(\chi(q)\). For fixed odd \(\chi\), the difference of the parity-constrained generating functions on the other three signs is therefore \(\chi(q)\) times a polynomial independent of \(\chi\): the other coefficients all equal \(4\) and the base coefficient is zero. Summing the odd characters gives zero unless \(q\in\{0,h\}\), precisely the missing addresses. With two marks at address \(2\) on rail zero and another rail, the second binomial-moment difference is \(64\). These two codes happen to be isomorphic, since the sparse rail is \(h\)-invariant; the example shows why the one-mark **named** criterion cannot be carried unchanged from full to partial support.

## Replay

```js
const k=4,N=8,R=1<<(k-1+3),h=1;
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const v=i=>i<k-1?(1<<i)*N:((1<<(k-1))-1)*N;
const m=(i,q)=>i<0?4:i===0?(q>1?8:0):8+2*(+(q===0)-+(q===h));
const pts=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),a:i<0?q:v(i)^q}))).filter(p=>p.n);
const shift=p=>p.a^(p.i===k-1?h:0);
const codes=[false,true].map(opp=>Array.from({length:R},(_,x)=>{
 const bits=pts.map(p=>dot(x&(opp?shift(p):p.a)));
 return {bits,w:bits.reduce((s,b,j)=>s+b*pts[j].n,0)};
}));
const led=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).map(w=>w.w).sort((a,b)=>a-b).join();
const moment=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).reduce((p,w)=>p+w.w*(w.w-1)/2,0);
for(const I of [[],...pts.map((_,j)=>[j])])
 if(led(codes[0],I)!==led(codes[1],I))throw Error('one mark detected');
const I=[0,1].map(i=>pts.findIndex(p=>p.i===i&&p.q===2));
if(moment(codes[0],I)-moment(codes[1],I)!==4*(4*2*2))throw Error('two mark leading moment');
```
