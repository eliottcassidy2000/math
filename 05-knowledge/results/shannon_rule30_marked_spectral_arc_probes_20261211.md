# A reversible spectral read of the first Rule 30 cone attachment

Lagrange's Smith-power theorem leaves the seven-vertex spectrum collision intact. Here a marked extension reads what the spectrum of the original board discarded. This is an exact read of the labeled attachment over a known parent, not an ordinary isomorphism invariant or a theorem about the distribution of physical Rule 30 rows.

## General arc derivative

Let A be the n-by-n skew adjacency of the parent, v the unknown sign column to one new vertex, and w a sign column to a chosen observer vertex. Form
```
B_s = [ A    v    w ]
      [ -v'  0    s ]
      [ -w' -s    0 ],   s = ±1.
```
Keep both extensions as strict tournaments. Set D(x)=det(xI−A), R=(xI−A)^−1. Schur complement gives
```
(det(xI−B_+)−det(xI−B_-))/(4D(x))
  = (w' R v − v' R w)/2
  = Σ_{j≥0} (w' A^(2j+1) v) x^(−2j−2).
```
In fact the lower 2-by-2 block of the complement has off-diagonal entries −s+v'Rv and s+w'Rv. Subtracting the determinants cancels everything except their odd cross-term. Thus a single reversed arc makes a linear measurement of the attachment from spectral data that were otherwise quadratic.

For a bank W of observers, let K be the span of all A^(2j+1)w. Equality of all these spectral differences is exactly v−v'∈K^⊥. More geometrically, decompose the range into eigenspaces E of A². Vandermonde interpolation shows that K is the direct sum, over negative eigenvalues of A², of the span of the projected A w in E. Consequently the least number of unrestricted real observer columns that span the range is the maximum dimension of such an E. The lower bound is dimensional and the upper bound follows by specifying a spanning family independently on each orthogonal E. There is no blanket claim of this minimum under the sign constraint.

If n is odd and A is a tournament skew adjacency, rank is n−1 (its even principal maximal minors are odd, by reduction mod 2). If a bank spans the range, only the kernel can be lost. Its primitive generator k has every entry odd: modulo 2 it spans the all-ones line. Two distinct sign columns differing by a nonzero multiple of k must differ in all entries, hence are antipodal, and all abs(k_i) must equal one. In that case the pair ±k is invisible even to the two full spectra for every w: Rk=k/x, the two off-diagonal bilinears agree, and their square is unchanged. Any one given attachment bit resolves that last pair.

## Exact first board

Use the guarded opposed cone convention of the Smith-power note. The five-vertex board attached by 111 is
```
 0 -1  1 -1  1
 1  0  1 -1  1
-1 -1  0 -1  1
 1  1  1  0  1
-1 -1 -1 -1  0
```
For w=(-1,-1,-1,-1,-1) and the same observer with coordinate 2 (one-based) flipped, four odd-moment rows A w,A³ w have the following first four columns:
```
 0  -2   2  -4
 0  22 -22  36
-2  -2   0  -2
14  22   0  22
```
Their determinant is 256. Thus the two spectral differences separate all 32 sign columns except the kernel pair ±(-1,1,1,-1,-1). In particular the original collision 01011 versus 00111 is already separated by one difference with the all-minus observer.

The **full** pair of spectra does better than one difference: choosing w=(1,-1,-1,-1,-1) gives exactly 16 fibers of size two, all split by the existing first attachment bit. Among all 32 sign observers this is optimal for the number of fibers (possible counts 4, 12, 15, 16). The full two-spectra read plus one prescribed bit therefore recovers all five attachment bits. To reproduce, write t_i=tr(B_s^(2i)). The odd polynomial's coefficients of x^5,x^3,x are −t₁/2, t₁²/8−t₂/4 and −t₁³/48+t₁t₂/8−t₃/6. These are Newton's identities after pairing opposite eigenvalues. Enumerate the binary columns using the following code.

```javascript
const A=[[0,-1,1,-1,1],[1,0,1,-1,1],[-1,-1,0,-1,1],
 [1,1,1,0,1],[-1,-1,-1,-1,0]];
const W=Array.from({length:32},(_,i)=>Array.from({length:5},(_,j)=>i>>j&1?1:-1));
const mm=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const tr=a=>a.reduce((s,r,i)=>s+r[i],0);
function sig(v,w,s){
 const B=[...A.map((r,i)=>[...r,v[i],w[i]]),[...v.map(x=>-x),0,s],[...w.map(x=>-x),-s,0]];
 const P=mm(B,B),Q=mm(P,P),[a,b,c]=[tr(P),tr(Q),tr(mm(Q,P))];
 return [-a/2,(a*a-2*b)/8,(-a*a*a+6*a*b-8*c)/48].join(',');
}
const bank=w=>W.map(v=>sig(v,w,1)+';'+sig(v,w,-1));
const sizes=[...new Set(W.map(w=>new Set(bank(w)).size))].sort((a,b)=>a-b);
const S=bank([1,-1,-1,-1,-1]);
if(sizes.join()!=='4,12,15,16'||new Set(S).size!==16||
 new Set(S.map((s,i)=>s+';'+W[i][0])).size!==32) throw Error('replay');
```
