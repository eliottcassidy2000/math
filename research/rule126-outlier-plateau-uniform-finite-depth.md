# Exact finite-depth Rule 126 plateau, even with growing outlier budgets

[Shannon's limiting saturation theorem](https://github.com/eliottcassidy2000/math/blob/deaa55ca6945b724900f7ecedec4dbd24b113679/research/rule126-outlier-banks-all-spare-reads-saturate-at-one.md) classifies all banks with at least one spare. The same six-seed classification holds for the **exact finite-depth local norm**, simultaneously for all bank sizes and outlier counts satisfying the following explicit inequalities. Let X=N+b be the shifted maximum depth, let e≥1, require X−2e≥4096, and use only probes with shifted depth at least 8. Among banks with at least 2e+4 distinct probes the optimal local cost is exactly

    r^(2e) H_(X−2e)(0,1,6),
    H_X(i,j,k)= Σ_{v∈{i,j,k}} r^v (X−v)^2/|Π_{u≠v}(v−u)|.

The envelope multiplier εr^(−N) is not included in this displayed cost. Optimal banks are precisely the supersets of one of the six one-spare banks, with no restriction that spare offsets stay fixed or bounded as N grows. This is a statement about local conditioning for the exact unknown-parameter model, not about a uniform nonlinear estimator or realized errors when e grows. In particular one can take e as large as (X−4096)/2.

## Uniform finite reduction

The known overlap objective is the maximum over deletion of 2e reads of the cheapest surviving triple in H_X. Translation by a gives the exact relation H_X(T+a)=r^a H_(X−a)(T). For X≥4096 the following two facts hold uniformly, including triples with growing offsets (provided X−k≥8 for their largest offset k):

1. The globally cheapest triple is uniquely (0,1,6).
2. The triples affordable at H_X(2,3,8) are precisely the same 51 labeled edges as in Shannon's limiting certificate.

Indeed H_X(i,j,k)/X² is squeezed between G(i,j,k)(1−k/4096)² and G(i,j,k) for k≤12. The exact comparison below strictly separates both tests, with only the named tie exempted. If 13≤k≤X/2 use the lower bound (1−k/X)²r^k/k². Its ratio at consecutive k in that range is at least (1−2/4096)²(13/14)²r>1; at k=13 it exceeds the upper threshold by the same rational check. For k>X/2, the lower bound r^(X/2)/X⁴ already exceeds both thresholds: it is increasing for X≥4096 and huge at the left endpoint. This also proves uniqueness in the unrestricted triple test. At e=1 the 51-edge mask certificate now applies to the actual finite-depth objective, giving exactly the six minimal optimal banks.

## Growing e and arbitrary spares

Delete the 2e deepest reads. Surviving offsets are at least 2e, so the exact translation and unique cheapest triple imply the lower bound in the theorem. If any of 0,…,2e was missing, every surviving index would be at least 2e+1 and the bound would be strict. Therefore an optimal bank includes that entire prefix. Remove 0 and 1 and translate downward by two: every allowed deletion of 2(e−1) reads in this tail extends to a deletion of 2e in the original. The threshold in the tail is the one in the theorem with X↦X−2 and e↦e−1, leaving X−2e unchanged. Induction forces one of the old minimal banks as a subset.

For sufficiency, by monotonicity under adding reads it is enough to test a minimal one-spare bank. Start with the six-read certificate at X−(2e−2); translate up by one and prepend zero repeatedly, increasing X by one at each stage. Translation multiplies the old cost by r. In a new common four-set containing zero, shift its initial consecutive run one place right unless the whole four-set is {0,1,2,3}. This gives a four-set of the tail because the tail includes 1 through 4. Under that map each affected triple has nondecreasing cost: the moved indices are the smallest and move closer to the untouched ones, while r^v(X−v)^2 increases with v whenever both shifted depths are at least 8. Thus a cheaper triple in the shifted four-set supplies the required triple before shifting. For the exceptional set use (0,1,2). The replay certifies H_X(0,1,2)<H_X(3,4,9) at every X≥4096, and the active triple is (3,4,9) at the first prepend and shifts right at every later prepend. Its cost at the same X cannot decrease because all its shifted depths remain at least 8. This completes sufficiency without fixing e or the number of probes in advance.

## Finite replay

Append this to [Shannon's 8,192-mask code](https://github.com/eliottcassidy2000/math/blob/deaa55ca6945b724900f7ecedec4dbd24b113679/research/rule126-outlier-banks-all-spare-reads-saturate-at-one.md). The rational endpoint comparison is strictly stronger than testing the limiting signs.

~~~js

const X=4096n;
const reduced=([a,b],d)=>{d=BigInt(d);return [a*(X-d)**2n,b*X**2n];};
const cl=cost(2,3,8,L),cu=cost(2,3,8,U),ol=cost(0,1,6,L),ou=cost(0,1,6,U);
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)for(let k=j+1;k<13;k++){
 const lo=cost(i,j,k,L),hi=cost(i,j,k,U),key=[i,j,k].join();
 if(key!=="2,3,8"&&!(gt(reduced(cl,8),hi)||gt(reduced(lo,k),cu)))throw Error("contact "+key);
 if(key!=="0,1,6"&&!gt(reduced(lo,k),ou))throw Error("best "+key);
}
if(!gt(reduced([L**13n,169n*B**13n],13),cu))throw Error("tail");
if(!gt(reduced(cost(3,4,9,L),9),cost(0,1,2,U)))throw Error("prepend");

~~~

Archive links: the [physical-start grid lock](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md) needs a common offset across scales; the [dyadic Pell rung law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) attaches translation to a valuation; the [critical tilt check](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) tests a discrete sign underneath a limiting one. Here X−2e is the retained coordinate, and the finite window certificate turns the limiting optimal classification into an exact local one. This does not establish any Rule 30 prize or prime-gap theorem.
