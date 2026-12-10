# Two spatially disjoint window charges strengthen the Singer-gap bound

**Result.** Every cyclic perfect difference set of \(q+1\) marks modulo \(q^2+q+1\) has largest circular gap
\[
 G\ \ge\ \frac32 q+
           \left(\frac12-\frac1{6\sqrt2}\right)\sqrt q
           -O(q^{1/4}).
\]
The square-root coefficient is \(0.3821488\ldots\), compared with \(5/6-\sqrt2/3=0.3619288\ldots\) in the [two-sided window bound](https://github.com/eliottcassidy2000/math/commit/fa9f62301f284fb0a054bf33942a40a2d3330937). The gain comes from charging two differences of capacity on disjoint sets of ranks in each short-gap run. This is a restricted result for perfect difference sets, not the full [finite Sidon problem](https://conjectures.io/problems/erdos30-erdos-30).

## 1. Local caps and a short run

Let \(B(t)=\sqrt t+O(t^{1/4})\) be a valid integer upper bound on the size of an integer Sidon set of span at most \(t\). For reference, for \(b\) ordered members use all gaps of rank-strides \(1,\ldots,k\), \(k<b\). The \(N=kb-k(k+1)/2\) positive gaps are distinct, so \(N(N+1)\le t k(k+1)\), because the sum at stride \(j\) is at most \(jt\) by telescoping. Choosing \(k\asymp t^{1/4}\) gives the stated bound. This applies to every unwrapped cyclic window of width \(2t<v\), since equality of two positive distances there would violate perfect difference uniqueness.

Set \(a=B(t)-1\) and \(p=B(2t)-1\); for large \(t\), \(a<p<2a\). In a run of \(b\) gaps at most \(t\), number the marks \(0,\ldots,b\). Let \(R_i,L_i\) be the numbers of later and earlier marks within distance \(t\). The uncoupled caps are
\[
        R_i\le\min(a,b-i),\qquad L_i\le\min(a,i).
\]
Their sum over all \(i\) is \(2f(b)\) where \(f(b)=\sum_{j=1}^b\min(j,a)\). Define deficits \(u_i=\min(a,b-i)-R_i\) and \(v_i=\min(a,i)-L_i\). Each short arc is counted twice in \(\sum(R_i+L_i)\), so the actual arc count is \(f(b)-\tfrac12\sum_i(u_i+v_i)\).

We measure two separate deficits for \(p\le b\le2p-a\). Put \(c=p-a\) and \(h=b-p\), so \(0\le h\le c\) and this range is below \(2a\) once \(t\) is large enough that \(2p<3a\).

1. **Same-center windows.** The backward and forward windows at \(i\) together occupy span \(2t\), so \(R_i+L_i\le p\). Thus
\[
 u_i+v_i\ \ge\
        \big[\min(a,i)+\min(a,b-i)-p\big]_+ .
\]
The sum of the right-hand sides is \(h(2a-p)\): the two edge ramps have values \(1,\dots,h\), and the middle plateau has height \(h\) on \(2a-b-1\) indices. Only indices \(c<i<b-c\) are charged.

2. **Separated windows.** For \(i=0,\ldots,h-1\), put \(j=i+B(2t)=i+p+1\). If \(R_i+L_j\ge j-i\), the two windows overlap in an actual mark between \(i,j\). Their union then holds at least \(j-i+1=B(2t)+1\) marks in width \(2t\), impossible. Therefore \(R_i+L_j\le p\); both uncoupled caps at these endpoints are \(a\), so \(u_i+v_j\ge2a-p\). This gives a second total deficit \(h(2a-p)\), charged only to the first \(h\) forward and last \(h\) backward indices. Those indices are outside the same-center charge because \(h\le c\).

Thus for a run of \(b\le2p-a\) gaps, with the case \(b<p\) following from the uncoupled bound, the short arc count is at most
\[
                         f(b)-(2a-p)(b-p)_+.                   \tag{1}
\]

## 2. Concentrate an upper budget, not the actual gaps

Let \(r=r(t)\) be the total number of gaps at most \(t\) in the circle. For \(t\le q/2\) a long gap exists by the mean gap, so the actual short runs are paths, and all \(t\) positive distances at most \(t\) are short arcs in those paths. We show
\[
                       t\le f(r)-(2a-p)(r-p)_+
                \qquad\text{when }r\le2p-a.                    \tag{2}
\]
If \(r\le p\), convexity and superadditivity of \(f\) suffice. Otherwise write \(\beta=2a-p\).
- If no individual run exceeds \(p\), discrete convexity bounds the sum by \(f(p)+f(r-p)\), since \(r<2p\). 
- If one run has \(b>p\), all others contribute at most \(f(r-b)\), and the large run contributes at most \(f(b)-\beta(b-p)\).

In either case write \(u\) for the small remainder (\(r-p\) or \(r-b\)), so \(u\le p-a=c\). The comparison with \(f(r)-\beta(r-p)\) costs at most \(f(u)-(a-\beta)u=f(u)-cu\le u(u+1)/2-cu\le0\), since \(c\ge1\) and \(u\le c\). This proves (2) without assuming the real gap set has a single run.

Now \(a=\sqrt t+O(t^{1/4})\), \(p=\sqrt{2t}+O(t^{1/4})\). If \(r>2p-a\) the required lower bound below already follows. If \(r\le p\), \(f(r)\le f(p)=(\sqrt2-1/2)t+O(t^{3/4})<t\) for large \(t\). Otherwise insert \(f(r)=ar-a(a-1)/2\) into (2), solve for \(r\), and obtain
\[
               r(t)\ \ge\ \left(\frac32\sqrt2-\frac12\right)\sqrt t
                              -O(t^{1/4}).
\]
Here the combined charge is essential. The coefficient solves \(1=C-\tfrac12-(2-\sqrt2)(C-\sqrt2)\). It lies strictly below \(2\sqrt2-1\), the upper end of the \(r\)-range needed for disjoint charging.

## 3. Pay the deficit against the largest gaps

The consecutive gaps are distinct by perfection. Their sum is \(v=q^2+q+1\), while the largest \(q+1\) integers allowed by \(G\) sum to \((q+1)G-q(q+1)/2\). As in the [initial short-gap ledger](https://github.com/eliottcassidy2000/math/commit/bc6ea248c03063f658e4ed8d5afccc6c4b43fa85), the deficit of the true sorted gaps is at least \(\sum_{t\le\lfloor q/2\rfloor} r(t)\). Substitute the new census and sum: the gain beyond \(3q/2\) is
\[
 \frac{\tfrac32\sqrt2-\tfrac12}{3\sqrt2}\sqrt q-O(q^{1/4})
              =\left(\frac12-\frac1{6\sqrt2}\right)\sqrt q-O(q^{1/4}).
\]
Cutting at the large gap unrolls all the marks into a shorter integer Sidon ruler; [Singer's construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4) supplies the cyclic sets at prime powers. No finite check improves the asymptotic by itself.

The exact finite replay computes the base and strengthened short-gap ledgers and the corresponding rounded gap bounds. It uses the sharper \(N(N+1)\) bound above and can be run without constructing any difference set. The columns are \(q\), old ledger, new ledger, old integer gap bound, new integer gap bound.

```js
function B(t){
 let cap=t+1;
 for(let k=1;k<=2*Math.ceil(t**.25)+2;k++){
  let rhs=t*k*(k+1);
  let N=Math.floor((Math.sqrt(1+4*rhs)-1)/2);
  while((N+1)*(N+2)<=rhs)N++;
  while(N*(N+1)>rhs)N--;
  cap=Math.min(cap,Math.max(k,Math.floor((N+k*(k+1)/2)/k)));
 }
 return cap;
}
function rail(t){
 const a=B(t)-1,p=B(2*t)-1;
 const f=r=>{const k=Math.min(r,a);return k*(k+1)/2+(r-k)*a;};
 let old=Math.ceil((Math.sqrt(8*t+1)-1)/2);
 while(old*(old+1)<2*t)old++;
 if(!(a<p&&p<2*a))return [old,old];
 let hi=Math.min(2*a-1,2*p-a)+1,lo=old-1;
 if(hi<old)return [old,old];
 while(lo+1<hi){
   const mid=(lo+hi)>>1;
   if(f(mid)-(2*a-p)*Math.max(0,mid-p)>=t)hi=mid;
   else lo=mid;
 }
 return [old,hi];
}
function run(qs){
 let sumOld=0,sumNew=0,ret=[],k=0;
 for(let t=1;t<=Math.floor(qs.at(-1)/2);t++){
  const [a,b]=rail(t);sumOld+=a;sumNew+=b;
  while(k<qs.length&&Math.floor(qs[k]/2)===t){
   const q=qs[k++],v=q*q+q+1,n=q+1;
   ret.push([q,sumOld,sumNew,Math.ceil((v+q*n/2+sumOld)/n),Math.ceil((v+q*n/2+sumNew)/n)]);
  }
 }
 return ret;
}
console.log(run([100,1000,10000,100000,1000000]));
```
