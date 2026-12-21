# Exact cut weight from two deleted shadows and their signed contact defect

This refines [Euclid’s positive weighted-cut representation](https://github.com/eliottcassidy2000/math/blob/e6e8e5001a62e399c9ce87b3ece95977e177c3ed/research/euclid-chan-pak-observation-tower-false-symmetry-and-cycle-cover-cuts.md) and [Erdős’s two-deletion bound](https://github.com/eliottcassidy2000/math/blob/ba1f81190bf5aed4b1c62c473016c59f307bd401/research/erdos-chan-pak-exact-extension-plateau-and-two-gain-classification.md). It is an exact one-step law, not a proof of Chan–Pak.

Let U=T−{i,j}, a_x=1[x→i], b_x=1[x→j], f_x=a_x−b_x. Let M_R(x,y) count ordered spanning path pairs with first path ending at x and second starting at y, and W_R(x,y)=M_R(x,y)+M_R(y,x). Then
```
W_T(i,j) = H(T−i) + H(T−j) + Σ_{x<y in U} f_x f_y W_U(x,y).
```
When the marked contact masks are nested, every nonzero sign of f agrees, so the exact cut weight is at least the sum of the two one-deletion counts. With zero or one disagreement there is no defect term. With exactly two disagreements the extra term is one named old cut weight, added for matching signs and subtracted for opposite signs. Its absolute value is at least twice H(U−{x,y}) by the two-deletion bound.

**Proof.** Partition U into an ordered pair of paths (P,Q), allowing empty paths. Write x for the last vertex of P and y for the first vertex of Q; use a_x=b_x=1 if P is empty and a_y=b_y=0 if Q is empty. The contribution to W_T(i,j) is a_x(1−b_y)+b_x(1−a_y), attaching i and j as terminal and initial vertices in either order. The two one-deletion contributions are a_x(1−a_y)+b_x(1−b_y), inserting a single vertex between P and Q. Subtraction gives f_x f_y; group orientations and note that empty boundaries contribute zero. This also proves independence of the mutual arc.

**One-defect sign law.** If f has only one nonzero coordinate at z, the count for i→j minus the count for j→i is
```
f_z · Σ_(P,Q) [1[x=z](1−b_y) + b_x 1[y=z]].
```
Only paths traversing the flipped arc contribute; subtract their two orientation counts, substitute a=b+f, and the displayed nonnegative sum is what remains after factoring out f_z. Thus the orientation that closes the triangle through the unique disagreement never gives fewer full paths. This selects a sign, not a prescribed gain.

The [asymmetric exponent character](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md) keeps a named defect rather than just a quotient size. Here the two shadow counts can lose a whole positive cut weight through an opposite-sign pair. The [mixed port repair](https://github.com/eliottcassidy2000/math/blob/a51dcea831b471d86e56d97d6bb8eece18813668/research/cauchy-chan-pak-two-port-tower-exact-mixed-repair.md) measures a different mixed term under module replacement. The older [rooted physical cone](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/session227_chan_pak_constructions_20261108/image_audit/AUDIT.md) explains why a positive envelope is not a physical selector.

## Replay

The endpoint dynamic program checks 10,648 marked pairs on all labeled tournaments of orders three through five.
```js
function arch(n,m){const A=Array.from({length:n},()=>new Uint8Array(n));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let r=(m>>k++)&1;A[i][j]=1-r;A[j][i]=r}return A}
function strong(A){for(let v=0;v<A.length;v++){let b=1<<v,old=-1;while(old!==b){old=b;for(let i=0;i<A.length;i++)if((b>>i)&1)for(let j=0;j<A.length;j++)if(A[i][j])b|=1<<j}if(b!==(1<<A.length)-1)return false}return true}
function sk(A,a,b){const n=A.length, mult=Array(n).fill(1);mult[0]=a;mult[1]=b;const w=Array(n).fill(1);for(let i=1;i<n;i++)w[i]=w[i-1]*(mult[i-1]+1);const full=w[n-1]*(mult[n-1]+1)-1;const dp=new Int32Array((full+1)*n);for(let i=0;i<n;i++)dp[w[i]*n+i]=1;for(let z=1;z<=full;z++)for(let i=0;i<n;i++)if(dp[z*n+i])for(let j=0;j<n;j++)if(A[i][j]&&Math.floor(z/w[j])%(mult[j]+1)<mult[j])dp[(z+w[j])*n+j]+=dp[z*n+i];let s=0;for(let j=0;j<n;j++)s+=dp[full*n+j];return s}
function p2(A){const n=A.length,N=1<<n,dp=new Int32Array(N*n),val=new Int32Array(N);val[0]=1;for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;for(let B=1;B<N;B++)for(let i=0;i<n;i++){const x=dp[B*n+i];val[B]+=x;if(x)for(let j=0;j<n;j++)if(A[i][j]&&!(B>>j&1))dp[(B|1<<j)*n+j]+=x}let s=0;for(let k=0;k<N;k++)s+=val[k]*val[N-1-k];return s}
function coeff(A,i,j){let n=A.length,N=1<<n,E=new Int32Array(N*n),S=new Int32Array(N*n);for(let M=1;M<N;M++)for(let v=0;v<n;v++)if(M>>v&1){let T=M^(1<<v);if(!T){E[M*n+v]=S[M*n+v]=1;continue}for(let w=0;w<n;w++)if(T>>w&1){if(A[w][v])E[M*n+v]+=E[T*n+w];else S[M*n+v]+=S[T*n+w]}}let d=N-1-(1<<i)-(1<<j),h=0,g=0;for(let v=0;v<n;v++)h+=E[d*n+v];for(let M=1;M<N-1;M++){let U=N-1-M;g+=E[M*n+i]*S[U*n+j]+E[M*n+j]*S[U*n+i]}return [g,h]}
for(let n=3;n<=5;n++)for(let mask=0;mask<2**(n*(n-1)/2);mask++){
const A=arch(n,mask);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const v=Array.from({length:n},(_,k)=>k).filter(t=>t!==i&&t!==j);
 const sub=a=>a.map(x=>a.map(y=>A[x][y]));
 const U=sub(v), f=v.map(x=>A[x][i]-A[x][j]);
 const h1=sk(sub([...v,i]),1,1),h2=sk(sub([...v,j]),1,1);
 let g=h1+h2;for(let x=0;x<v.length;x++)for(let y=x+1;y<v.length;y++)if(f[x]&&f[y])g+=f[x]*f[y]*coeff(U,x,y)[0];
 const q=coeff(A,i,j)[0];if(g!==q)throw Error([n,mask,i,j,g,q]);
}}
```
