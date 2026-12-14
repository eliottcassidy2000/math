# The first quarter-cost collision in any mixed-prime bank is at 45H/4

Using the [exact mixed-prime padding norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), call a normalized cost a **quarter cost** here if it is not a half-integer (in the window below we show its denominator necessarily divides four). No bank has a quarter cost below \(45/4\). At \(45/4\), **exactly** the banks containing 2, 3 and 5 have such a cost, with one footprint up to global sign, extended along binary factors on every extra sheet. This lowers the [previous witness upper bound \(47/4\)](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md). The lower bound and uniqueness use a complete finite enumeration of only 700 array pairs after the analytic reduction.

## 1. Reduce every bank to two possible charts

Work with \(K=45/4\). A block whose sitewise maximum genuinely needs at least three high axes is necessary for a cost outside \(\tfrac12\mathbb Z\): if at most two axes are high, strip all binary factors and use the common site parity in the two-axis sum. Each high prime \(r\) costs at least \(br\) in its block \(b\). If \(b=2\), the sheet 2 is excluded and the third smallest possible prime is 7; if \(b\ge3\), the third smallest candidate is at least 5. Thus three high axes can occur only at \(b=1\). There can be no additional block on top of a threshold witness, because all nonzero blocks cost at least one and the analytic reduction plus census gives no earlier quarter-cost block.

Let \(r\) be the largest high prime. Candidates are \(r=5,7,11\). Its largest exponent is two, because the next level costs at least \(r^2>K\). Write the slices \(A_0,A_1,A_2\) along \(r\), with \(A_1=-A_0-A_2\). The norm in the \(r\) direction alone is
\[
 \frac{\|A_0\|_1+\|A_2\|_1}{2^{k}},
\]
where \(k\) counts the other unstripped axes. When \(r=7\) or 11, \(K<2r\). Dividing \(A_2\) by \(r\) preserves all the other coordinate divisibilities. The normalized raw mass \(\|A_2/r\|_1/2^k\) is less than 2. It cannot have a high old coordinate, since the raw slice bound on such a coordinate is its prime, at least 2. Hence \(A_2\) is exactly \(r\) times a binary unit checkerboard, up to sign. This uses the [old-axis mass observation](https://github.com/eliottcassidy2000/math/blob/eb82d441fb4e6a7b4d4177a3ce9af4cfc4f1d432/research/mixed_prime_even_slice_mass_removes_separation_and_extends_insertion_20261214.md).

The first slice then has normalized raw mass at most \(K-r\), so any old prime exceeding \(K-r\) is binary in \(A_0\), and consequently in \(A_1\) as well. At \(r=11\) this leaves no nonzero \(A_0\) (minimum normalized raw mass one) and no other high axis. At \(r=7\) only 2 and 3 can be high along with it. At \(r=5\), there are already only two smaller primes. Therefore after binary stripping, the only possible charts for a quarter are \((2,3,5)\) and \((2,3,7)\).

## 2. Finite bounds, result, and witness

In the two charts, the \(r\)-axis constraint gives \(\|A_0\|_1+\|A_2\|_1\le45\); \(\|A_2\|_1\ge4r\). On the two old axes, an entry at exponent \(j\ge2\) of prime \(p\) forces total absolute slice-array mass at least \(4p^{j-1}\). Hence \(A_0\) fits into 4 rows (2-levels 0–3) and 3 columns (3-levels 0–2). Likewise \(\|A_2/r\|_1\le 45/r\le9\): the 3-axis is binary, and the 2-axis has at most levels 0,1,2. Thus \(A_2/r\) is \((x,y,z)\) times one alternating column pair, with \(x+y+z=0\), \(2\mid z\), and \(2r(|x|+|y|+|z|)\le45\). These are necessary bounds, and every pair passing them and the printed norm check is an actual discrepancy by the bounded-core norm theorem.

The complete check gives 558 array pairs in the \(r=5\) chart, and 142 in the \(r=7\) chart, before the sitewise maximum cutoff. The \(r=7\) chart has only costs in \(\tfrac12\mathbb Z\). The only raw norm congruent to 2 modulo 4 through 90 in the \(r=5\) chart is 90, exactly two arrays, related by sign. A positive orientation of the high slice gives
\[
 A_0=\begin{pmatrix}
 -4&1&3\\2&1&-3\\2&-2&0\\0&0&0
 \end{pmatrix},\qquad
 A_2=\begin{pmatrix}
 5&-5&0\\-5&5&0\\0&0&0\\0&0&0
 \end{pmatrix},\qquad A_1=-A_0-A_2 .
\]
All arrays with other denominator behavior were eliminated analytically, not by assuming the bank was small. Raw norm 90 is divided by \(2^3=8\), yielding \(45/4\), or 1350 sites at \(H=120\) in the three-sheet bank.

### Standalone exact replay

~~~js
const norm=A=>A.reduce((s,a)=>s+Math.abs(a),0);
function run(r,U){const raw=U/2,slack=raw-4*r, hA=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++){const z=-x-y;if(z%2||2*r*(Math.abs(x)+Math.abs(y)+Math.abs(z))>raw||!(x||y||z))continue;const a=Array(12).fill(0);[x,y,z].forEach((v,i)=>{a[3*i]=r*v;a[3*i+1]=-r*v});hA.push(a);}
const L=Array.from({length:3},(_,i)=>{const d=2**Math.max(0,i-1),l=[];for(let a=-slack;a<=slack;a++)for(let b=-slack;b<=slack;b++){let c=-a-b,k=Math.abs(a)+Math.abs(b)+Math.abs(c);if(k<=slack&&a%d===0&&b%d===0&&c%(3*d)===0)l.push([a,b,c,k]);}return l;});
let hist={},aCount=0,visits=0;
for(const a of L[0])for(const b of L[1])for(const c of L[2]){let d=a.slice(0,3).map((v,i)=>-v-b[i]-c[i]),k=norm(d)+a[3]+b[3]+c[3];if(k>slack||d[0]%4||d[1]%4||d[2]%12)continue;aCount++;
const aa=[...a.slice(0,3),...b.slice(0,3),...c.slice(0,3),...d];for(const cc of hA)if(k+norm(cc)<=raw){visits++;const A=[aa,aa.map((v,i)=>-v-cc[i]),cc];let cost=0;for(let i=0;i<4;i++)for(let j=0;j<3;j++)for(let t=0;t<3;t++){let p=0,q=0,w=0,z=A[t][3*i+j];for(let ii=0;ii<i;ii++)p+=A[t][3*ii+j];for(let jj=0;jj<j;jj++)q+=A[t][3*i+jj];for(let tt=0;tt<t;tt++)w+=A[tt][3*i+j];cost+=Math.max(Math.abs(p)+Math.abs(p+z),Math.abs(q)+Math.abs(q+z),Math.abs(w)+Math.abs(w+z));}if(cost<=U)hist[cost]=(hist[cost]??0)+1;}}
return {r,U,hist,aCount,visits,high:hA.length};}
const a=run(5,90), b=run(7,90);
const quarters=o=>Object.entries(o.hist).filter(([n])=>Number(n)%4!==0);
if(a.visits!==558 || b.visits!==142 ||
   JSON.stringify(quarters(a))!==JSON.stringify([["90",2]]) ||
   quarters(b).length!==0) throw Error(JSON.stringify({a,b}));
console.log({a,b});
~~~

The [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) suggests using one direction to pin the choices and preserving the remaining local maxima through replay. Here the largest high sheet limits the other active axes, but only the exact sitewise norm identifies the first quarter. This is a finite collision-spectrum theorem, not an Erdős #600 resolution.
