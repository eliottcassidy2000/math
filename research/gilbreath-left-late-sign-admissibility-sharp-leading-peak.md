# Prime admissibility preserves the leading height of the left late sign

In the weak right-minus-left orientation, put the sole negative comparison at the **left** boundary of depth \(h=P-4\), for \(P\ge16\). This is the [latest full-rank boundary row](https://github.com/eliottcassidy2000/math/blob/4b594977d520471154180b0412f5f9099b59bd8e/research/gilbreath-latest-full-rank-boundary-sign-quartic-height.md) at dyadic widths. Its exact unconstrained height is
\[
W(P)=1+\binom{P-2}{4}+\binom{P-2}{2}.
\]
A prime-admissible tape exists with peak at most **\(W(P)+O(P^2)\)**, so imposing the whole local prime wheel does not alter the quartic leading coefficient \(1/24\). This theorem is for the left placement, not the [quadratic unconstrained right placement](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md). At widths 16 and 32 the *exact* admissible left peaks are **1108 and 27875**, attained by one tape each.

## Admit the prefix, then set the last three endpoint residues

Use the [boundary inverse formula](https://github.com/eliottcassidy2000/math/blob/1b53400faaa84e1b27ed2293c8e97fdba24bdb17/research/gilbreath-midpoint-negative-height-catalan-barrier.md). Start the row at depth \(h\) with
\[
y_i=1+d_1\binom i1+d_2\binom i2+d_3\binom i3,\qquad 0\le i<4.
\]
For the predecessor choose its index-1 entry zero. At the two final inverse stages choose the first entry in row 1 to be one and the source first entry to be \(b\in[1,15]\); all other lower constants are zero. Work in half-gap units. For endpoint index \(s<h\), the cumulative offset is \(bs+\binom s2\). The next two offsets, at \(h,h+1\), receive respectively the corrections 1 and \(h\). The three \(d_j\) do not affect any of these offsets. Their first affected endpoint indices are respectively \(h+2,h+3,h+4\), with coefficient one in the first affected coordinate. Thus their last-three endpoint matrix is triangular with unit diagonal.

For primes \(q\ge13\), the quadratic prefix takes at most \((q+1)/2\) distinct residues, and there are only five more offsets to add. Hence some class is still missing. At \(q=7,11\) the prefix plus the first two extra offsets necessarily misses a class. For \(q=3,5\), choose \(b\bmod q\) making the prefix plus those two extra offsets miss a class. To check this for every \(h\bmod q\), the allowed \(b\) sets are:
- \(q=3\): \(\{0,1\},\{2\},\{2\}\).
- \(q=5\): all, \(\{0,3,4\}\), all, all, \(\{1,2,3,4\}\).

CRT chooses the indicated \(b\in[1,15]\). Finally pick \(d_1,d_2,d_3\in[0,1154]\) to set the three last offsets to **zero** mod \(3\cdot5\cdot7\cdot11\) using the triangular register. Zero was already present at each prime. These changes cost \(\sum_j d_j\binom{P-1}{3-j}\) in source peak; the change from \(b\) and the slope costs only \(O(P)\). Now double the offsets to protect the parity wheel; this changes none of the odd-prime checks. Thus the local wheel is satisfied, with the proven additive upper cost in half-gap units. Admissibility does not produce consecutive primes.

## Exact finite checks

Any positive weak tape with this sole reversal is obtained by choosing nonnegative initial Newton differences at row \(h\), with \(y_0\ge1\), then the arbitrary nonnegative index-1 anchor in row \(h-1\), then the nonnegative lower initial constants (source first entry at least one). All source coefficients are nonnegative. Bounding the last source entry therefore bounds every increment individually; the following exhausts the bounded simplex exactly. For width 16 the minimizing half-gap tape is \((1,2,\ldots,11,13,24,81,314,1108)\). For width 32 it is \((2,3,\ldots,28,30,57,410,3715,27875)\). At width 8 and midpoint \(h=4\), the exact admissible left peak is 46, with tape \((2,3,4,6,9,14,24,46)\). These are peak rather than total-span optima.

The [prime-wheel orientation comparison](https://github.com/eliottcassidy2000/math/blob/b06ed4cb11d8d0887428475a1228e5424275b800/research/gilbreath-midpoint-increasing-orientation-sharp-prime-wheel-span.md) prices a different objective. The [factorial seed chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/factorial-moment-lift-with-descending-seed-precision.md) supplies the natural triangular variables. The [separate guard-register idea](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-wheel-suffix-partitions-and-color-pair-clearance.md) motivates separating the two early tail addresses from the final three, which can be paid for independently in CRT.

### Replay of exact finite peaks (Node or browser)


```js

const c=(n,k)=>{let v=1;if(k<0||k>n)return 0;for(let j=1;j<=k;j++)v=v*(n-j+1)/j;return v};
function a(w,h,V){
 const y=Array.from({length:w-h},(_,i)=>1+V.slice(h).reduce((s,d,j)=>s+d*c(i,j),0));
 let z=[V[h-1]+y[0]];for(let i=0;i<y.length;i++)z.push(z[i]+(i===0?-y[0]:y[i]));
 for(let r=h-2;r>=0;r--){let b=[V[r]+(r===0?1:0)];for(const u of z)b.push(b.at(-1)+u);z=b}
 return z;
}
function work(w,h,cap){
 const base=a(w,h,Array(w).fill(0)),ray=Array.from({length:w},(_,j)=>a(w,h,Array.from({length:w},(_,i)=>+(i===j)))).map(z=>z.map((v,i)=>v-base[i])).sort((u,v)=>v.at(-1)-u.at(-1));
 const Q=[];for(let p=3;p<=w+1;p+=2)if(Q.every(q=>p%q))Q.push(p);
 let bound=cap,stats=[0,0],best=[];
 const V=base.slice();
 function check(){
  stats[0]++;
  for(const q of Q){let x=0,B=1;for(const v of V){x=(x+v)%q;B|=1<<x}if(B===(1<<q)-1)return;}
  stats[1]++;if(V.at(-1)<bound){bound=V.at(-1);best=[];}best.push(V.slice());
 }
 function walk(j){
  if(j===ray.length){check();return}
  const u=ray[j];let k=0;
  while(V.at(-1)<=bound){walk(j+1);for(let i=0;i<w;i++)V[i]+=u[i];k++;}
  for(let i=0;i<w;i++)V[i]-=k*u[i];
 }
 walk(0);return {w,h,base:base.at(-1),weights:ray.map(v=>v.at(-1)),bound,stats,best};
}

for(const [w,h,v] of [[8,4,46],[16,12,1108],[32,28,27875]]) {
  const r=work(w,h,v);if(r.bound!==v||r.best.length!==1)throw Error(JSON.stringify(r));
  console.log(r.best[0]);
}
```
