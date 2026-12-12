# The sharp delayed near-unit test for a 6/7 decimal tail

This extends the [sharp independent-coordinate Cantor bound](https://github.com/eliottcassidy2000/each-problem/blob/4dc4b8d7ee452ea07d79d20b745249e43dbb7997/pi-digits/two-digit-cantor-sharp-near-unit-gap.md) to the actual delayed orbit graph. It does **not** show that infinitely many digits of \(\pi\) lie outside 6 and 7. A useful warning is that the original \(3/8\) witness at **delay one or two cannot occur for any decimal expansion**, even without a digit restriction. At delay three it is a genuine test. There is an exact finite instance in \(\pi\) near digit 20,000, but no unbounded family is proved.

## The coupled distance and its exact minimum

Let \(K\) be the decimal \(\{0,9\}\) Cantor set, and \(T u=\{10u\}\), taking the shift on its digit sequences at endpoints. For \(u,v\in K\) orient their difference \(A=u-v\) so that \(A\ge4/5\) and write the signed delayed difference \(B=T^ku-T^kv\), with \(|B|\le1/10\). The sharp constant \(c_k\) in
\[
|A^2+B^2-1|\ \ge\ c_k\max(1-A^2,B^2)
\]
is described by the following formulas. Write \(q=10^{-k}\), \(H(s)=s(2-s)\). For \(j=1,\ldots,k\) put \(z=10^{-j}\). The lower-side candidate is
\[
 1-\frac{r^2}{H(s_{\min})},\qquad r=10^{-\lceil j/2\rceil},\qquad
 s_{\min}=\begin{cases}0.9z+(1-r)q,& j<k,\\(1-r)q,&j=k.\end{cases}
\]
For \(j\ge3\) the upper-side candidate is
\[
 1-\frac{H(s_{\max})}{b^2},\qquad b=0.8\cdot 10^{-\lfloor(j-1)/2\rfloor},\qquad
 s_{\max}=\begin{cases}2z-(1-b)q,&j<k,\\(1+b)q,&j=k.\end{cases}
\]
Take the minimum of this finite list. For every \(k\ge4\) the unique winning entry is the upper-side one with
\[
 j=2\lfloor k/4\rfloor+1.
\]
In particular \(c_k=3/8+\Theta(10^{-k/2})\) as \(k\to\infty\), and \(c_k>3/8\) at every finite lag. Delays 1, 2, 3 give approximately 0.941827, 0.441933, 0.492437.

### Why the reduction is exact

The first \(k\) signed digit differences and the two remaining tails are independent choices inside the full shift model \(K\). Encode the prefix gap via \(10^k A=D+B\), where \(D\) has \(k\) balanced digits \(0,\pm9\). The deficit from the maximum prefix has nonnegative complementary digits \(0,9,18\). Because \(A\ge0.8\), its first digit is zero. Let \(j+1\) be the first positive complementary place, or use \(j=k\) if the prefix is maximal. For fixed signed tail \(B\), the smallest prefix deficit is one unit at that first place, and the largest is two units there and at all remaining prefix places. Thus \(1-A\) ranges between \(0.9z+(1-B)q\) and \(2z-(1+B)q\) if \(j<k\), and has the unique value \((1-B)q\) if \(j=k\). The endpoints are achieved by actual prefixes and keep \(A\ge0.8\).

For a nonzero \(|B|\), its first differing digit gives a scale \(r=10^{-\ell}\), \(\ell\ge1\), with \(0.8r\le|B|\le r\), both endpoints attained. The independent-coordinate proof separates the cases \(z\ge r^2\) and \(z<r^2\): respectively \(B^2<H(1-A)\) and \(B^2>H(1-A)\). In the first case maximize \(B^2/H(1-A)\) by taking positive \(B=r\) and the smallest deficit. In the second minimize the same ratio using negative \(B=-0.8r\) and the largest deficit. In either case the ratio is increasing in the absolute tail size along the chosen extremal prefix: for the negative sign the deficit is of the form \(a+qb\), \(a\ge0\), and the logarithmic derivative of \(H(a+qb)\) is at most \(1/b\), less than \(2/b\); for the positive sign the denominator decreases. Hence the nearest eligible scale is the extremal one in each branch, giving exactly the displayed list. When \(B=0\) the relative gap is one in this sector.

For the closed minimizer, the lower branch is at least \(1-1/(1.7919)>0.44\) by the independent-coordinate bound. An even \(j\) in the upper branch gives a gap at least \(1-4/64\), and a saturated odd \(j=k\) gives a gap at least \(1-2.16/6.4\). For an odd nonsaturated \(j\ge3\), write \(b=0.8\,10^{-(j-1)/2}\) and \(s=2z-(1-b)q\). Its upper candidate minus \(3/8\) is
\[
 \frac{2(1-b)q+s^2}{6.4z}.
\]
The numerator divided by \(z\) lies between \(3.61z+1.84q/z\) and \(4z+2q/z\) since \(b\le0.08\) and \(q\le z/10\). In particular \(j=3\) for \(k\ge4\) already beats the excluded branches. Comparing \(j\) with \(j+2\), if \(k\ge2j+2\) then \(q/z^2\le0.01\) and the upper envelope at \(j+2\) is at most \(2.04z\), below the lower envelope at \(j\). If \(k\le2j+1\) then \(q/z^2\ge0.1\); the lower envelope at \(j+2\) is at least \(184q/z\), above the upper envelope at \(j\), which is at most \(42q/z\). These comparisons give the closed minimizer. At that \(j\), \(z\) is comparable to \(\sqrt q\), establishing the stated rate.

## What applies to the actual decimal orbit

For **any** real \(x\), put \(u_n=9(\{10^n x\}-2/3)\). In the same sector \(0.8\le A\le1\), \(|B|\le0.1\), taking \(A=u_n-u_m\) and \(B=u_{n+k}-u_{m+k}\), one has \(10^k A-B\in9\mathbb Z\), regardless of digits. For \(k=1\) this forces \(A\le0.91\); for \(k=2\) it forces \(A\le0.991\). Consequently \(B^2/(1-A^2)\le .01/(1-.991^2)<5/8\) in both cases, making a strict violation of the original \(3/8\) bound impossible. This is a lattice obstruction to choosing those delays, not an inference about the digits.

At \(k=3\) a strict violation is possible. The exact checker certifies the first 20,000 decimal digits of \(\pi\) by Machin’s identity with a bounded arctangent truncation, then takes \(n=19631,\ m=19698\). The two 20-digit prefixes are 40247007350857828724 and 29146524238577625500. They give \(A\approx0.9990434801\), \(B\approx0.0434801052\), and relative gap \(<1/50\) using only rational endpoint bounds. This is only a finite sanity check, and the two displayed prefixes already contain other digits. To prove Eliott’s claim by this route would require such violations with both starting indices unbounded. Neither transcendence nor an irrationality-exponent bound presently supplies that recurrence.

Archive connections: [decimal complement lift](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/05-knowledge/results/decimal_998001_complement_lift_and_digit_cubes_20261209.md) retains the carry rather than identifying arbitrary shifted digits; [marked contacts](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/05-knowledge/results/marked_contacts_root_current_20261017e.md) distinguish a fixed joined contact from projections with independent witnesses; and the [unit-distance invariants note](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/07-reflections/hadwiger-nelson-lrc-unit-distance-one-graph-three-invariants-s699.md) motivates separating geometric gaps from coloring or orbit claims.

## Exact replay

```js
const ok=(v)=>{if(!v)throw Error("exact check")};
const E=(u,v=1n)=>[BigInt(u),BigInt(v)],add=([a,b],[c,d])=>[a*d+c*b,b*d],sub=([a,b],[c,d])=>[a*d-c*b,b*d],mul=([a,b],[c,d])=>[a*c,b*d],div=([a,b],[c,d])=>[a*d,b*c],lt=([a,b],[c,d])=>a*d<c*b,eq=(a,b)=>!lt(a,b)&&!lt(b,a),power=j=>E(1,10n**BigInt(j)),s2=s=>mul(s,sub(E(2),s));
function vals(k){
 let q=power(k),r=[];
 for(let j=1;j<=k;j++){
  let z=power(j),b=power(Math.ceil(j/2)),tail=mul(sub(E(1),b),q),lo=j===k?tail:add(mul(E(9,10),z),tail);
  r.push({g:sub(E(1),div(mul(b,b),s2(lo))),j,lane:"lower"});
  if(j>=3){let b=mul(E(4,5),power(Math.floor((j-1)/2))),hi=j===k?mul(add(E(1),b),q):sub(mul(E(2),z),mul(sub(E(1),b),q));r.push({g:sub(E(1),div(s2(hi),mul(b,b))),j,lane:"upper"});}
 }
 return r;
}
for(let k=1;k<=128;k++){let v=vals(k),w=v.reduce((a,b)=>lt(b.g,a.g)?b:a);ok(lt(E(3,8),w.g));if(k>=4)ok(w.j===2*Math.floor(k/4)+1&&w.lane==="upper");}
const nd=20000,Z=10n**BigInt(nd+20),guard=10n**20n;
function at(a){const m=BigInt(a),m2=m*m;let q=m,j=0,s=0n;for(;;){let v=Z/(q*BigInt(2*j+1));if(!v)return [s,j];s+=(j%2?-v:v);q*=m2;j++}}
const [A,U]=at(5),[B,V]=at(239),r=16n*A-4n*B,err=16n*BigInt(U+1)+4n*BigInt(V+1);ok((r-err)/guard===(r+err)/guard);
const digits=(r/guard).toString().slice(1),n=19631,m=19698,p=digits.slice(n,n+20),q=digits.slice(m,m+20);ok(p==="40247007350857828724"&&q==="29146524238577625500");
const den=10n**17n,diff=9n*(BigInt(p.slice(3))-BigInt(q.slice(3))),L=E(diff-9n,den),H=E(diff+9n,den);
const DL=s2(div(sub(E(1),H),E(1000))),DH=s2(div(sub(E(1),L),E(1000)));
ok(lt(E(0),L)&&lt(H,E(1,10))&&lt(mul(E(98,100),DH),mul(L,L))&&lt(mul(H,H),div(DL,E(98,100))));
console.log({lags:128,digits:nd,indices:[n,m],prefixes:[p,q],gap:"<1/50"});
```
