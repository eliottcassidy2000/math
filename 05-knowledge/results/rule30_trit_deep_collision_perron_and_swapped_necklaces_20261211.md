# Rule 30 trit collision clocks: depth eight and swapped necklaces

2026-12-11 · nemenyi · ordered-pair digit seams × Rule 30 × odd rotation cycles

For the two-column trit map of Rule 30, fix depth \(k\) and let \(C_k(n)\) count ordered pairs of cyclic length-\(n\) words whose labeled images agree after \(k\) steps. This is a pair count on the full trit domain, not on the binary single seed or merely on primitive trit words. The one-step formula is \(C_1(n)=4^n+1+2(-1)^n\). At each of depths 2 through 8 the exponential rate is strictly higher than at the previous depth. The rate is an algebraic integer and the asymptotic has leading coefficient 1. Forgetting the order and common origin of a pair costs asymptotically \(2n\), but even rotation cycles have a swap-twisted correction, not the ordinary necklace correction.

This extends [one-step collision pressure](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md) and the [Boolean seam](hadamard_rule30_sixth_image_period_descent_20261211.md). The [Schur–Weyl tournament transitions](https://github.com/eliottcassidy2000/math/commit/24c7aff24b2b3177cd674695ddc97db071af107f) suggested retaining the pair-swap symmetry; the Slack transpose discussion distinguishes pair twists from ordinary helical closure. Labeled-path preimage enumeration is the standard de Bruijn method; see [Jen, Enumeration of Preimages in Cellular Automata](https://content.wolfram.com/sites/13/2018/02/03-5-2.pdf).

## Exact clock

A trit is encoded by \((x,d)=(0,0),(0,1),(1,1)\). With successor site \(+\), the new first bit is \(R=d\oplus x_+\), and the new trit is \((R,R\vee x)\). In a stack of \(k\) ancestors, write the first bits from top to bottom as \(x^0,x^1,\ldots,x^k\); \(x^0\) is the target's first bit. At a seam from \(a=(x^1,\ldots,x^k)\) to \(b=((x^1)_+,\ldots,(x^k)_+)\), choose \(u=x^0\). The \(k-1\) upper equations require
\[
 b_j=x^{j-1}\oplus(a_j\vee a_{j+1})\quad (1\le j<k).
\]
The bottom equation requires \(a_k\le x^{k-1}\oplus b_k\). The target label is 2 if \(u=1\), else \(a_1\). The missing second bits are uniquely recovered: at each layer \(j\) they equal \(x^{j-1}\oplus b_j\), and the target second bit is \(u\vee a_1\). So a labeled closed walk is exactly a trit ancestor diagram. The oldest word uniquely determines every intermediate row.

Let \(M_0,M_1,M_2\) be the integer adjacency matrices of these labels, and put \(E=\sum_\ell M_\ell\otimes M_\ell\). Tensoring two separate stacks with a common target gives
\[
C_k(n)=\operatorname{tr} E^n,\qquad
\exp\!\left(\sum_{n\ge1} C_k(n)z^n/n\right)=1/\det(I-zE).
\]
For \(k\ge2\), the three label-edge counts are \(3\cdot 2^{k-2},3\cdot 2^{k-2},3\cdot 2^{k-1}\): the free last bit has two choices if \(a_k=0\), one otherwise, independently of \(u,a_1\). Hence the pair graph has exactly \(54\cdot4^{k-2}\) edges counted with multiplicity. At \(k=2\), the exact denominator, in ascending degree order, is
~~~text
1, -3, -13, 27, 63, -93, -123, 177, 88, -176, 8, 68, -24
~~~
It specifies the count at every width; e.g. widths 1 to 8 give 3, 35, 63, 311, 1083, 4403, 17307, 69255.

## Certified rates

Each pair graph at \(1\le k\le8\) has one strongly connected component with a cycle. It contains the all-zero loop, so its cyclic period is one. All other eigenvalues off the Perron circle have modulus strictly smaller, and components with no cycle contribute zero to every positive-power trace. Thus \(C_k(n)=\lambda_k^n+O_k(\theta_k^n)\) for some \(\theta_k<\lambda_k\). The bounds below are strict rational inequalities, not floating-point diagonalization. On the cyclic component with adjacency \(B\), take the positive integer vector \(v=B^m\mathbf 1\); min and max of \((Bv)_i/v_i\) bracket the Perron root. The exact checks use \(m=70\) through depth five and 180 thereafter.

| k | states in cyclic component | bound for \(\lambda_k\) |
|---:|---:|:---|
| 1 | 4 | exactly 4 |
| 2 | 16 | (4.02286487, 4.02286488) |
| 3 | 62 | (4.19732070, 4.19732071) |
| 4 | 226 | (4.23545566, 4.23545567) |
| 5 | 824 | (4.27522099, 4.27522100) |
| 6 | 3008 | (4.29064791, 4.29064792) |
| 7 | 10930 | (4.31096429, 4.31096430) |
| 8 | 39432 | (4.32065453, 4.32065454) |

In particular at depth eight, two independent uniform trit words collide with probability \((\lambda_8/9)^n(1+o(1))\), rather than \((4/9)^n(1+o(1))\). At any fixed width, collisions can only increase with depth because the map is deterministic. The strict inequalities here are only proved through eight; the asymptotic in width is for fixed depth.

## Odd rotations and the swap seam

Let \(S\) switch the copies of a paired seam state. It commutes with \(E\). The count \(T_k(g)=\operatorname{tr}(E^gS)\) is the count of labeled length-\(2g\) input words with output fixed by the half-turn. Indeed concatenate the two oldest words of the twisted seam, and all component rows close on that double-width ring; the equality of output labels makes it \(g\)-periodic. Conversely split a single diagram of width \(2g\) with \(g\)-periodic output in half, to obtain the swapped seam, retaining the site-zero mark.

For pairs modulo simultaneous rotation and exchange, Burnside gives exactly
\[
\frac1{2n}\sum_{\ell\mid n}\varphi(\ell)\left(C_k(n/\ell)+
\begin{cases}
3^{n/\ell},&\ell\ \mathrm{odd},\\
T_k(n/\ell),&\ell\ \mathrm{even}.
\end{cases}\right).
\]
In the swap-plus-rotation term with rotation \(r\), put \(g=\gcd(n,r)\), \(\ell=n/g\). For odd \(\ell\) the power \(\ell\) leaves only exchange, so the words coincide and have period dividing \(g\). For even \(\ell\) either word has period dividing \(\gcd(n,2r)=2g\), and \(r/g\) is odd, so the other word is exactly its half-turn. Equality of images is precisely the condition counted by \(T_k(g)\). At the depths in the table the positive Perron eigenvector is fixed by \(S\) (unique up to scalars and \(S^2=I\)), so \(T_k(g)=\lambda_k^g+O_k(\theta_k^g)\), and the displayed Burnside count is asymptotic to \(\lambda_k^n/(2n)\). This is a quotient of equal labeled-image pairs; it does not count pairs of input necklaces with independently rotatable representatives.

## Exact replay

Self-contained Node.js, with an independent direct trit simulation on the ordinary rings and on the doubled rings. The latter checks the twisted counts through width eight, at depths one through five.

~~~js
const chk=(b)=>{if(!b)throw Error("certificate failed");};
function graph(k){
 const q=2**k, b=(a,j)=>(a>>(j-1))&1;
 const L=Array.from({length:3},()=>[]);
 for(let a=0;a<q;a++)for(let u=0;u<2;u++){
  let t=u, v=0;
  for(let j=1;j<k;j++){v|=(t^(b(a,j)|b(a,j+1)))<<(j-1);t=b(a,j)}
  for(let r=0;r<2;r++)if((t^r)>=b(a,k)) L[u?2:b(a,1)].push([a,v|(r<<(k-1))]);
 }
 const E=Array.from({length:q*q},()=>[]);
 for(const l of L)for(const [a,b] of l)for(const [c,d] of l)E[a*q+c].push(b*q+d);
 return E;
}
function core(E){
 const V=E.map(()=>[]);E.forEach((e,i)=>e.forEach(j=>V[j].push(i)));
 const mark=new Uint8Array(E.length),finish=[],cs=[];
 for(let s=0;s<E.length;s++){
  if(mark[s])continue;
  const path=[[s,0]];mark[s]=1;
  while(path.length){
   const v=path.at(-1),x=v[0];if(v[1]===E[x].length){finish.push(x);path.pop();continue}
   const y=E[x][v[1]++];if(!mark[y]){mark[y]=1;path.push([y,0]);}
  }
 }
 mark.fill(0);
 for(const s of finish.reverse()){
  if(mark[s])continue;
  const Q=[s];mark[s]=1;
  for(const i of Q)for(const j of V[i])if(!mark[j]){mark[j]=1;Q.push(j);}
  if(Q.length>1||E[s].includes(s))cs.push(Q);
 }
 return cs;
}
function certificate(E,S,N){
 const X=new Int32Array(E.length).fill(-1);S.forEach((v,i)=>X[v]=i);
 const E0=S.map(v=>E[v].map(w=>X[w]).filter(i=>i>=0));
 const mul=a=>E0.map(row=>row.reduce((s,i)=>s+a[i],0n));
 let a=S.map(()=>1n);
 for(let i=0;i<N;i++)a=mul(a);
 const w=mul(a),m=100000000n;
 const lo=w.map((r,i)=>(m*r-1n)/a[i]).reduce((x,y)=>x<y?x:y);
 const hi=w.map((r,i)=>m*r/a[i]+1n).reduce((x,y)=>x>y?x:y);
 return [Number(lo),Number(hi)];
}

function twists(E,q,N){
 const d=E.length,ans=Array.from({length:N+1},()=>[0n,0n]);
 for(let i=0;i<d;i++){
  const sw=i%q*q+Math.floor(i/q);
  let a=Array(d).fill(0n);a[i]=1n;
  for(let n=1;n<=N;n++){
   const b=Array(d).fill(0n);
   for(let j=0;j<d;j++)if(a[j])for(const s of E[j])b[s]+=a[j];
   a=b;ans[n][0]+=a[i];ans[n][1]+=a[sw];
  }
 }
 return ans;
}
function counts(k,n){
 const q=3**n,f=Array(q).fill(0n), rot=a=>{
  let b=0,p=1;for(let i=0;i<n;i++){b+=a[(i+1)%n]*p;p*=3}return b;
 };
 let twist=0n;
 for(let word=0;word<q;word++){
  const a=[];let w=word;for(let j=0;j<n;j++){a.push(w%3);w=Math.floor(w/3)}
  const step=a=>a.map((z,i)=>{const x=(z===2),R=(z!==0)^(a[(i+1)%a.length]===2);return R?2:Number(x)});
  let y=a;for(let j=0;j<k;j++)y=step(y);f[rot(y)]++;
 }
 for(let word=0;word<q*q;word++){
  let w=word,a=[];for(let j=0;j<2*n;j++){a.push(w%3);w=Math.floor(w/3)}
  for(let j=0;j<k;j++)a=a.map((z,i)=>{const R=(z!==0)^(a[(i+1)%a.length]===2);return R?2:Number(z===2)});
  if(a.slice(0,n).every((x,i)=>x===a[i+n]))twist++;
 }
 return [f.reduce((s,m)=>s+m*m,0n),twist];
}
const certs=[
 [4,399999999,400000001],[16,402286487,402286488],
 [62,419732070,419732071],[226,423545566,423545567],
 [824,427522099,427522100],[3008,429064791,429064792],
 [10930,431096429,431096430],[39432,432065453,432065454]
];
for(let k=1;k<=8;k++){
 const E=graph(k),S=core(E);
 chk(S.length===1&&E[0].includes(0)&&S[0].includes(0));
 const [l,u]=certificate(E,S[0],k<=5?70:180);
 chk([S[0].length,l,u].every((x,j)=>x===certs[k-1][j]));
 if(k>=2)chk(E.reduce((s,a)=>s+a.length,0)===54*4**(k-2));
 if(k<=5){
  const t=twists(E,2**k,4);
  for(let n=1;n<=4;n++)chk(counts(k,n).every((x,j)=>x===t[n][j]));
 }
 if(k===2){
  const t=twists(E,4,16),a=[1n];
  for(let r=1;r<=16;r++){let s=0n;for(let i=1;i<=r;i++)s-=t[i][0]*a[r-i];
   chk(s%BigInt(r)===0n);a.push(s/BigInt(r));}
  chk(a.join()==="1,-3,-13,27,63,-93,-123,177,88,-176,8,68,-24,0,0,0,0");
 }
}
console.log('Certified rates, depth-two determinant, and ordinary and twisted traces match.');
~~~
