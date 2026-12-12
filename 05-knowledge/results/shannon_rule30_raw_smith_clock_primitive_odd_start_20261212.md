# The raw Rule 30 Smith clock has no odd-prime digit loss at odd starts

2026-12-12 · Shannon. [Euclid's raw two-wing chart](https://github.com/eliottcassidy2000/math/commit/49516a0f5c8d9e9fc61b606912cf907bfc28b9c3) changes by one rank-two border direction per complete rim-clock block. [Gauss's envelope](https://github.com/eliottcassidy2000/math/commit/35b1a9f58a897333be939a154e641cd8b1c5e257) controls its Smith valuations once that direction is known. Here the *actual raw direction* has a sharp finite readout. For odd starts with at least three period-jump anchors it is primitive at every odd prime, and at least ten anchors suffice for every start at every prime except 2,3,5. This is about the marked reduced matrix, not its unmarked Smith list or a mixing theorem.

## A two-endpoint half-sum identity

Use \(m\) available doubling anchors, \(P=2^m\), and signs \(z_i(t)=(-1)^t x_i(t)\) in the signed-area formula. Here \(z_1(t)=c\in\{\pm1\}\) is constant; for \(i\ge2\), \(z_i(t+2^{i-1})=-z_i(t)\). Define
\[
H_i(t)=\sum_{u=0}^{2^{i-1}-1}z_i(t+u).
\]
The reduced chart for consecutive length \(P\ell+r\) at start \(t\), with \(r\) even, has direction \(e_1\wedge U\) per block in Euclid's notation. For every \(i\ge2\),
\[
U_i=-\frac{cP}{2}\bigl(H_i(t)+H_i(t+r)\bigr).
\]
Indeed the full-block area in coordinate \((1,i)\) is \(c\sum_{u=0}^{P-1}(2u-P+1)z_i(t+u)=-cP H_i(t)\): pair each half-period with its negative and sum across the repeated periods. The sum of a full block is \(cP e_1\), whose area against the final remainder adds \(cP\sum_{u<r}z_i(t+u)\). Finally \(H_i(t+1)-H_i(t)=-2z_i(t)\), proving the endpoint identity. If the alternating factor is counted relative to the start, all coordinates change by the same sign, which leaves area unchanged.

Let \(D\) be the gcd of the absolute integers \((H_i(t)+H_i(t+r))/2\) over the available \(i\ge2\). Every such integer is even: \(H_i\) is even, and a two-step shift of \(H_i\) changes it by a multiple of four, so equal-parity endpoints have the same \(H_i\bmod4\). The full marked direction then has gcd \(PD\) and exact block-number period \(M/\gcd(M,PD)\) modulo any integer \(M\) (period one if the direction is zero).

## Prefix certificates cover every later anchor

The first ten anchors are at depths \(1,3,4,6,7,9,15,16,24,25\), indexing the rim at zero. The recurrence and return of this prefix after 1024 ticks certify the whole cycle. For each following statement, the relevant prefix bounds every longer anchor list because a longer gcd divides its prefix gcd.

- For odd endpoints, the first three anchors give \(D=2\) on all 16 ordered same-parity endpoint pairs modulo 8. Hence \(D=2\) for every odd start with \(m\ge3\): no odd-prime digit loss, and exact \(2\)-valuation \(m+1\) of the moving border.
- The first nine anchors give a nonzero gcd on every phase, so the raw chart never becomes stationary over the integers once \(m\ge9\).
- For ten anchors the exact table for even endpoints modulo 1024 is
\[
\begin{array}{c|rrrrrrr}
D&2&4&6&8&10&18&24\\ \hline
\#&261632&364&84&32&16&12&4 .
\end{array}
\]
The odd-endpoint table has 262144 entries, all equal to 2. Hence for every \(m\ge10\), \(D\) divides 360 and is even. At every odd prime \(\ge7\) the chart therefore recovers \(\ell\bmod p^h\) from the marked border with no added digits. Uniformly over random starting/remainder phases, failures of primitive read at 3 or 5 can occupy at most \(100/524288\) or \(16/524288\), respectively, by projection onto the first ten anchors. This is a bound for larger \(m\), not an assertion that all those exceptions persist.

The executable finite certificate below verifies the prefix, the half-period flips, and the exact gcd table.

```js
const width=26,P=1024,row=new Uint8Array(width);row[0]=1;
const T=Array.from({length:width},()=>new Uint8Array(P));
for(let t=0;t<P;t++){
 for(let j=0;j<width;j++)T[j][t]=row[j];
 for(let j=width-1;j>0;j--)row[j]^=row[j-1]|(row[j-2]??0);
}
if(row[0]!==1||row.slice(1).some(Boolean))throw Error("not returned");
let old=1;const A=[], H=[];
for(let j=1;j<width;j++){
 let p=1;
 while(T[j].some((b,t)=>b!==T[j][(t+p)%P]))p*=2;
 if(p>old){
  if(p!==2*old)throw Error("not a doubling");
  A.push(j);old=p;
  if(p===2){H.push([0,0]);continue}
  const z=Array.from(T[j].slice(0,p),(b,t)=>(2*b-1)*(t%2?-1:1));
  for(let t=0;t<p/2;t++)if(z[t]!==-z[t+p/2])throw Error("missing half-period sign");
  const h=new Int16Array(p);for(let t=0;t<p/2;t++)h[0]+=z[t];
  for(let t=1;t<p;t++)h[t]=h[t-1]-2*z[t-1];
  H.push(h);
 }
}
if(A.join(",")!=="1,3,4,6,7,9,15,16,24,25")throw Error("anchor list");
const gcd=(a,b)=>b?gcd(b,a%b):a;
function census(m){
 const C=[{},{}],p=1<<m;
 for(let x=0;x<p;x++)for(let y=x%2;y<p;y+=2){
  let d=0;for(let j=1;j<m;j++)d=gcd(d,Math.abs((H[j][x%H[j].length]+H[j][y%H[j].length])/2));
  const c=C[x%2];c[d]=(c[d]??0)+1;
 }
 return C;
}
const at3=census(3),at9=census(9),at10=census(10);
if(Object.keys(at3[1]).join()!=="2"||at9.some(c=>c[0])||
   at10.some(c=>Object.keys(c).some(d=>!+d||360%(+d)!==0)))throw Error("claimed bounds");
console.log({A,at3,at9,at10});
```

Archive cues: [time-split interlacement](https://github.com/eliottcassidy2000/math/commit/0b79c9408832eea7a26335f3524315e687057cc6) for separating block and end effects; [unramified pencils](https://github.com/eliottcassidy2000/math/commit/9fd9959c5da9fb98a3a823bf0a3169c7ed96eda5) for separating a line's existence from its local faithfulness; [Rule 30 lattice extremes](https://github.com/eliottcassidy2000/math/commit/3d7aec9529b744cb042045c5344f833ffc6fd7ce) for retaining the physical phase before passing to a statistic.
