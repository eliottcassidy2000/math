# Erdős #885: moving residue clusters separates five-adic resonance from collisions

[Ramanujan's normalized determinant](https://github.com/eliottcassidy2000/math/commit/e46e749468c39ea6a8de510f1f616d86e216a784) has a smooth five-adic resonance. Here the extra determinant valuation has a geometric tail even after **fixing every within-residue difference**, not just after fixing one coordinate. This gives the joint law of its excess valuation and the two Vandermonde valuations in the common unit branch. This is a Haar model for local offsets, not a law for positive integer square grids or a resolution of the five-by-five case.

## Translate a whole cluster, not one node

Use Ramanujan's normalized variables \((0,a_1,\ldots,a_4)\) and \((0,b_1,\ldots,b_4)\) in \(\mathbb Z_5\), with \(S=\sum a_i,\ T=\sum b_i\). The normalized determinant \(F\) is a restricted integral series, and **as a series**
\[
F\equiv 2(1+S)(1+T)-1\pmod5.
\]
Let \(V_s\) be the product of the two Vandermondes in the scaled offsets, before the factor \(5R\) on each axis. Its valuation is the actual node Vandermonde product's valuation minus 20. The excess of the curvature determinant over the actual node Vandermonde product is \(E=2+v_5(F)\).

Fix every labeled residue in both offset lists modulo 5. Unless \((1+S)(1+T)=3\bmod5\), \(v_5(F)=0\). In the resonant case, the residue pairs \((S,T)\) are exactly \((0,2),(2,0),(1,3),(3,1)\). In particular one axis has a nonzero sum and so has a nonzero occupied residue class. Choose such a residue cluster on that axis, of size \(m\) with \(1\le m\le4\). Translate **every** node in the cluster by \(5u\); the anchor 0 is not in it. Within-cluster differences stay exactly fixed; differences across clusters remain units. Thus \(v_5(V_s)\) is unchanged, even when the cluster contains nodes sharing arbitrarily many extra digits.

For a cluster on the \(a\)-axis, the restricted series \(G(u)=F(a+5u\,\mathbf{1}_{\rm cluster},b)/5\) has reduction \(G(0)+2m(1+T)u\) modulo 5. To see that this holds coefficientwise, write \(F\) as its displayed reduction plus 5 times an integral restricted series; substituting the translation and subtracting the value at \(u=0\) makes this latter term divisible by 25. The displayed slope is a unit in every resonant pattern (the \(b\)-axis is symmetric). Therefore \(G\) is a bijective isometry. With independent Haar offsets, condition on the first digits, all other clusters, and the exact differences within the chosen cluster. A translation digit \(u\in\mathbb Z_5\) remains uniform: for the remaining Haar lifts \(t_i\), the change of coordinates \((t_i)\mapsto(t_1,(t_i-t_1)_{i>1})\) preserves product Haar measure. Hence conditional on **all** within-cluster differences and first-digit labels,
\[
 \Pr(v_5(F)=j)=(4/5)\,5^{-(j-1)},\qquad j\ge1,
\]
in every resonant pattern. In particular the tail is independent of the Vandermonde valuation once the first-digit pattern is given. No such independence is asserted before observing that pattern.

## An exact joint generating function

Let \(G_n(z)\) be the generating function of the Vandermonde valuation of \(n\) independent Haar points of \(\mathbb Z_5\); equivalently for one point fixed at 0 by subtracting the first point. Set \(G_0=G_1=1\). Splitting by five first-digit boxes proves
\[
 G_n(z)=5^{-n}\sum_{n_0+\cdots+n_4=n}
 \binom{n}{n_0,\ldots,n_4}\,
 z^{\sum_j\binom{n_j}{2}}\prod_jG_{n_j}(z).
\]
For \(n\ge2\), move the all-in-one term to the left to solve recursively with denominator \(1-5^{1-n}z^{\binom n2}\). For an occupancy partition \(\lambda\) of 5 let \(W_\lambda=z^{\sum\binom{\lambda_j}{2}}\prod_j G_{\lambda_j}(z)\). The table gives the number of labeled first-digit lists with first label fixed 0 and fixed sum \(S\), by shape. A nonzero sum column is the count **per** nonzero residue (nonzero residue classes are symmetric by scaling).

| Shape | \(S=0\) | Each \(S\ne0\) |
|---|---:|---:|
| 11111 | 24 | 0 |
| 2111 | 0 | 60 |
| 221 | 60 | 30 |
| 311 | 40 | 20 |
| 32 | 0 | 10 |
| 41 | 0 | 5 |
| 5 | 1 | 0 |

The counts follow by enumerating \(5^4\) labels and are replayed below. Weight the two columns by \(W_\lambda\), and call the resulting polynomials in the \(W_\lambda\)'s \(Z(z),N(z)\). Write
\[
 A(z)=((Z+4N)/625)^2,\qquad B(z)=(2ZN+2N^2)/625^2.
\]
Then the exact bivariate probability generating function is
\[
 \mathbb E[z^{v_5(V_s)}w^E]
   = w^2\left[A(z)-B(z)+B(z)\frac{4w}{5-w}\right].
\]
Indeed, \(A\) is the overall collision law and \(B\) counts the four resonant sum pairings weighted by that law. A given digit pattern leaves within-cluster lifts independent across different clusters, and the translation argument separates the tail at that pattern.

For example, if each axis has five distinct first digits then both sums vanish and resonance is impossible. The minimum scaled Vandermonde valuation on resonance is exactly 1: one axis has five distinct digits; the other has exactly one repeated pair, not repeated at the next digit. The joint probability of \(v_5(V_s)=1\) and resonance is \(2304/390625\), from \(2(24)(60)(4/5)\) ordered inputs weighted by the chance the repeated pair separates. The baseline probability of resonance is \(B(1)=4/25\), agreeing with the marginal law. Thus the first resonant row necessarily pays one extra factor of five in *spatial* spacing before it can pay a factor in the normalized determinant.

## Archive draws and replay

* [Canonical root clusters from port divisibility](https://github.com/eliottcassidy2000/math/commit/95d7499a00ba70b98b626e72c1eea954326c053a) suggests keeping the entire congruence partition, since pair valuations determine local blocks.
* [Translation block ranks in the honeycomb](https://github.com/eliottcassidy2000/math/commit/37ce0276e697822dbe2a85891d6942a059862db5) suggests moving a full group of coordinates. Here the cluster size is a unit and the translation preserves every internal difference; this is not a claim about the archived graph's spectra.
* [Collatz population Haar and 3-adic coupling](https://github.com/eliottcassidy2000/math/commit/d2e58afdb08fb6b86de9261de7a1c364695a11d2) suggests stating precisely what has been conditioned on before claiming a Haar law. Here the law is only for independent local offsets.

The replay checks all 390,625 ordered first-digit pattern pairs by their occupancy and sum counts, then checks 3,125 direct finite normalized-determinant reads, along rigid cluster motions. The latter direct square-root/determinant routine is adapted from Ramanujan's replay.

```js

const counts=new Map(), pairs=new Map();
const B=n=>n*(n-1)/2;
for(let z=0;z<625;z++){
 const a=Array.from({length:4},(_,i)=>Math.floor(z/5**i)%5), p=[1,0,0,0,0];
 for(const x of a)p[x]++;
 const shape=p.filter(Boolean).sort((a,b)=>b-a).join("");
 if(!counts.has(shape))counts.set(shape,[0,0,0,0,0]);
 counts.get(shape)[a.reduce((s,x)=>s+x,0)%5]++;
}
let res=0;
for(const A of counts.values())for(const B of counts.values())for(let s=0;s<5;s++)for(let t=0;t<5;t++)if((1+s)*(1+t)%5===3)res+=A[s]*B[t];
for(const [ka,A] of counts)for(const [kb,C] of counts){
 let v=[...ka+kb].reduce((s,x)=>s+B(+x),0);
 const k=A[0]*C[2]+A[2]*C[0]+A[1]*C[3]+A[3]*C[1];
 pairs.set(v,(pairs.get(v)||0)+k);
}
{
const I=[[1,2,3,4],[1,2,3,5],[1,2,3,6],[1,2,4,5]];
const df=n=>n<=1?1n:BigInt(n)*df(n-2), fac=n=>n<2?1n:BigInt(n)*fac(n-1);
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const sm=l=>l.reduce((a,b)=>a+b,0);
const w=l=>l.reduce((a,i)=>a*(2n**BigInt(i))*fac(i),1n);
function det(A){if(!A.length)return 1n;return A[0].reduce((s,a,i)=>s+(i%2?-1n:1n)*a*det(A.slice(1).map(row=>row.filter((_,j)=>i!==j))),0n);}
function mod(a,m){return (a%m+m)%m;}
function inv(a,b){for(let j=1n;j<b;j++)if(mod(a*j,b)===1n)return j;throw Error([a,b]);}
const mm=(X,Y)=>det(X.map(x=>Y.map(y=>df(2*x+2*y-3))));
const P=mm(I[0],I[0]),W=w(I[0]);
function c(X,Y){let k=sm(X)+sm(Y)-20;
 let a=(-5n)**BigInt(k)*mm(X,Y)*W*W,b=P*w(X)*w(Y),t=g(a,b);a/=t;b/=t;
 return mod(a*inv(b,25n),25n);}
const want=[[1,7,0,15],[7,17,0,0],[0,0,0,0],[15,0,0,0]];
if(String(I.map(i=>I.map(j=>c(i,j))))!==String(want)) throw Error("table");
function root(A,z,p,k){let q=z,M=p;for(let t=1;t<k;t++,M*=p){
  let ok=false;for(let d=0n;d<p;d++){const a=q+d*M;if((a*a-A)%(M*p)===0n){q=a;ok=true;break;}}if(!ok)throw Error("no root");
}return q;}
function van(X){return X.reduce((v,a,i)=>X.slice(0,i).reduce((z,b)=>z*(a-b),v),1n);}
function val(x){if(!x)return Infinity;let v=0;while(x%5n===0n){v++;x/=5n;}return v;}
function F(X,Y,z,M=25n){const R=z*z,Q=X.map(x=>Y.map(y=>root(R+x+y,z,5n,75)));
 const A=X.slice(1).map((_,i)=>Y.slice(1).map((_,j)=>Q[i+1][0]+Q[0][j+1]-Q[i+1][j+1]-Q[0][0]));
 const U=det(A)*W*W*R**18n,D=P*van(X)*van(Y);
 const q=g(U,D);if(D/q%5n===0n)throw Error("fraction");
 return mod(U/q*inv(mod(D/q,M),M),M);
}
const sum=X=>X.reduce((s,x)=>s+x,0n);
const e2=X=>X.reduce((s,x,i)=>s+x*sum(X.slice(0,i)),0n);

const deck=[[0,0],[1,2880],[2,8640],[3,15360],[4,15480],[5,9600],[6,5040],[7,2800],[8,1400],[9,800],[10,200],[11,120],[12,110],[13,40],[14,20],[16,10],[20,0]];
if(JSON.stringify([...pairs].sort((a,b)=>a[0]-b[0]))!==JSON.stringify(deck)||res!==62500)throw Error("first digit deck");
let seed=257242676, scans=0;
function random(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return BigInt(seed>>>12)%5n;}
while(scans<125){
 const offsets=()=>[0n,...Array.from({length:4},(_,i)=>random()+5n*BigInt(100*(i+1)))];
 const a=offsets(),b=offsets();
 if(mod((1n+sum(a))*(1n+sum(b)),5n)!==3n)continue;
 const pivot=a.some(z=>z%5n)?a:b,c=pivot.find(z=>z%5n)%5n;
 const X=a.map(x=>5n*x),Y=b.map(y=>5n*y), v0=val(van(X)*van(Y));
 const seen=new Set();
 for(let t=0n;t<25n;t++){
  const aa=a.map(x=>pivot===a&&x%5n===c?x+5n*t:x);
  const bb=b.map(x=>pivot===b&&x%5n===c?x+5n*t:x);
  const XX=aa.map(x=>5n*x),YY=bb.map(y=>5n*y);
  if(val(van(XX)*van(YY))!==v0)throw Error("moving cluster changed the spacing valuation");
  const f=F(XX,YY,1n,125n);
  if(f%5n)throw Error("not resonant");
  seen.add(f/5n);
 }
 if(seen.size!==25)throw Error("cluster dial not onto");
 scans++;
}
globalThis.output={firstDigitPairs:625*625,resonant:res,clusterReads:scans*25};
}

output;
```
