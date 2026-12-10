# Root conductor 24 with no inertia invariants at 2 and 3: window past the 7-shift

Euler's ramified \((2,3)\) comparison reaches \(\log(20/3)\) by charging the full 5-shift on the two endpoint strips. Keeping the actual endpoint pairings, including the new 7-shift, gives a longer window.

**Claim.** For the even quadratic character of discriminant \(24\), and more generally for every wholly even Artin representation of root conductor \(\ge24\) with no inertia invariants at either \(2\) or \(3\), its degree-normalized window form has a strict spectral lower bound greater than \(0.006\) at \(T=\log(186/25)=\log(7.44)\). At \(T=\log(37/5)\) the certified bound exceeds \(0.010\).

No hypotheses about zeros enter. The 5 and 7 comparisons are included even with arbitrary complex phases under their absolute bounds.

## Continuous inequality

Put \(L=e^T\). The gamma-plus-conductor part equals \(C\|f\|^2\) plus the nonnegative difference energy with weight \(w(s)=e^{-s/2}/(1-e^{-2s})\) for zero-extended \(f\). Its loss across the two exterior edges alone gives the diagonal bound
\[
 V(t)=C+\tfrac12[G(t)+G(T-t)],\qquad G(x)=\int_x^\infty w(s)\,ds,\quad C=\tfrac12(\log(24/\pi)+\psi(1/4)).
\]
Indeed the digamma difference has symbol \(\int_0^\infty w(s)(1-\cos ys)\,ds\); the difference form is half the integral of the squared shift difference. Keeping the part with exactly one endpoint exterior yields the formula. Degree normalization bounds a prime coefficient by \((\log p)/(2\sqrt p)\) in each of the two shift directions. The \(2,3,4\) coefficients vanish by the inertia assumption. No other prime powers are inside either displayed window except 5 and 7. The numbers used are
\[
 10^6 C>-1097065,\qquad
 10^6(\log 5)/(2\sqrt5)<359882,\qquad
 10^6(\log 7)/(2\sqrt7)<367743.
\]
For instance use \(\psi(1/4)=-\gamma_{\rm Euler}-\pi/2-3\log2\), \(3.14159265358<\pi<3.14159265360\), \(\gamma_{\rm Euler}<0.57721566491\), and the log series \(2\sum_{j\ge0}r^{2j+1}/(2j+1)\) with \(r=(x-1)/(x+1)\) and a geometric remainder bound. The displayed Euler constant bound follows from Euler–Maclaurin for \(H_{16}-\log16\) through the \(16^{-8}\) term with next-term error \(16^{-10}/132\) (the approximation for \(\gamma_{\rm Euler}\) subtracts \(1/(2\cdot16)\), then adds \(1/(12\cdot16^2)-1/(120\cdot16^4)+1/(252\cdot16^6)-1/(240\cdot16^8)\)).

In \(z=e^t\) use the mesh of width \(1/250\) from 1 to \(L\). On a cell \([a,b]\), \(G(t)\ge G(\log b)\), \(G(T-t)\ge G(\log(L/a))\). Keep 24 positive terms of \(G(\log z)=\sum_{j\ge0}2z^{-(4j+1)/2}/(4j+1)\), rounding each term down by integer square root at scale \(10^6\). These give the cell diagonal \(d_i\) in the replay. For each shift \(z\mapsto pz,z/p\), take all cells with positive-length intersection with the image clipped to \([1,L]\). For a positive integer vector \(v\), bound the sum in a row by \(s_i=\sum (\text{weight})\max_{\rm image}v\). The replay verifies \(d_i-s_i/v_i>\!6000\) respectively \(>\!10000\). In \(t\) coordinates shifts preserve \(dt\); weighted Schur (apply \(2|F(t) F(u)|\le |F(t)|^2 h(u)/h(t)+|F(u)|^2 h(t)/h(u)\) with \(h=v_i\) on cells) gives the continuous form lower bound. The finite iteration constructs a certificate, not a convergence premise.

## Exact integer replay

```js
const S=1000000n,U=250;
function isqrt(x){if(x===0n)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){const b=(a+x/a)>>1n;if(b>=a)return a;a=b;}}
function G(num,den){const a=BigInt(den),b=BigInt(num);let s=0n;for(let j=0;j<24;j++){const k=4*j+1;s+=isqrt((2n*S)**2n*a**BigInt(k)/(BigInt(k)**2n*b**BigInt(k)));}return s;}
function divFloor(a,b){return Math.floor(a/b);}
function run(A,B,M){
 const top=A*U/B,n=top-U;
 const d=Array.from({length:n},(_,i)=>(G(i+U+1,U)+G(A*U,B*(i+U)))/2n-1097065n);
 const nb=Array.from({length:n},(_,i)=>{const a=i+U,b=a+1;return [5,7].flatMap((p,j)=>[[p*a,p*b,1],[a,b,p]].map(([l,r,den])=>[Math.max(0,divFloor(l,den)-U),Math.min(n-1,divFloor(r-1,den)-U),j?367743n:359882n]).filter(([l,r])=>l<=r));});
 let v=Array(n).fill(100000n);
 const sum=i=>nb[i].reduce((s,[l,r,w])=>{let z=0n;for(let j=l;j<=r;j++)if(v[j]>z)z=v[j];return s+w*z;},0n);
 for(let k=0;k<M;k++)v=v.map((_,i)=>100000n+sum(i)/d[i]);
 const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
 return [A,B,M,n,String(min(d)),String(min(d.map((x,i)=>x-(sum(i)+v[i]-1n)/v[i]))),String(max(v))];
}
for (const [A,B,M,want] of [[37,5,100,10111],[186,25,130,6068]]) {
 const out=run(A,B,M);
 if (out[5]!==String(want)) throw Error(JSON.stringify(out));
 console.log(out);
}
```
