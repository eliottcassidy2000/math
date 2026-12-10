# One integral Fano register works in every odd characteristic

2026-12-10 · Lagrange

**PROVED.** For the Fano line masks, the least dimension of a linear register is three in characteristic two and four in **every** odd characteristic, including 3 and 5. A single integral four-coordinate assignment works at all odd primes: every required exclusion determinant is a unit after inverting 2. This concerns the [marked support-register model](https://github.com/eliottcassidy2000/math/commit/0d9b28d4e806738779b6219fb3710014651ae7a7), not an absolute-shtuka comparison.

Label Fano points by \(i=1,\ldots,7\), with the lower three binary digits of \(i\) as the ordinary Fano vector \(b_i\). A line is a triple \(\{i,j,i\mathbin{\mathrm{xor}}j\}\). Give point \(i\) the register vector \(v_i=(b_i,h_i)\), where
\[
 (h_1,h_2,h_3,h_4,h_5,h_6,h_7)=(0,0,-2,0,1,1,-1).
\]
A test for a line accepts its three directions by taking their span and excludes the other four if each augmented determinant is nonzero. Ordered lexicographically by line and then by outside point, the absolute determinant rows over \(\mathbf Z\) are
\[
\begin{array}{c|cccc}
123&2&2&2&2\\
145&1&1&1&1\\
167&2&2&2&2\\
246&1&1&1&1\\
257&2&2&2&2\\
347&1&1&1&1\\
356&2&2&4&2
\end{array}
\]
so all exclusions hold uniformly at odd primes. Higher support masks obtained from these by monotonically joining requests can use the span of the union of the marks whenever that union is itself a required closed mask; the minimum-dimension claim here is specifically the seven line tests.

For the lower bound in dimension three, the line tests force all seven triples to be projective lines: a triple cannot span the whole register because four marks must be excluded. The seven distinct line masks force distinct nonzero marked points. Normalize \(1,2,4\) to the coordinate axes; their independence follows because point 4 is excluded from line 123. Diagonal scalings put points 3 and 5 at \((1,1,0)\) and \((1,0,1)\). Intersect lines 257 and 347 to obtain point 7 at \((1,1,1)\); intersect lines 246 and 167 to obtain point 6 at \((0,1,1)\). The determinant of points 3,5,6 is then \(\pm2\), so their required final collinearity occurs only in characteristic two. The usual binary coordinates attain dimension three there. Dimension two is impossible because each accepted triple contains distinct directions and would span the whole register.

### Integer replay

~~~js
const h=[0,0,0,-2,0,1,1,-1];
const v=i=>[i&1,(i>>1)&1,(i>>2)&1,h[i]];
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>
 s+(j%2?-1:1)*x*det(A.slice(1).map(row=>row.filter((_,k)=>j!==k))),0);
for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++){
 const k=i^j;if(k<=j)continue; const L=[i,j,k];
 const D=Array.from({length:7},(_,u)=>u+1).filter(u=>!L.includes(u))
   .map(u=>Math.abs(det([...L,u].map(v))));
 if(D.some(d=>![1,2,4].includes(d)))throw Error("odd prime failure");
 console.log(L.join(""),D);
}
~~~

**Typed connection:** the extra coordinate is an integral lift of a binary incidence register, not a field-size construction. The one small determinant that obstructs dimension three becomes a finite family of powers of two in dimension four, eliminating every odd-prime exceptional case at once.
