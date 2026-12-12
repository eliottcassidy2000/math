# Diagonal phase locking improves global Rule 30 honeycomb stability

For a spatially and temporally periodic Rule 30 orbit, let \(B\) count centers whose spatial length-five zero-indicator word is not a rotation of \(11000\). If \(B<\min(n,h)\) for spatial width \(n\) and temporal period \(h\), a single honeycomb wave agrees everywhere except at most
\[
   B+\left\lfloor \frac{\max(B-4,0)^2}{16}\right\rfloor
\]
sites. When \(B<12\) the bound is simply \(B\). This improves the quadratic term in [Nemenyi's sparse global estimate](https://github.com/eliottcassidy2000/math/commit/dfbe0ae8134ba228a650024baec25cd07b507072). It leaves their \(20\delta nh\) bound on \(B\) unchanged. These are periodic cylinder statements, not a single-seed result.

## The phase-locking stencil

Let \(w=11000\) periodically. In centered coordinates the zero-indicator obeys \(z'_{i}=1\mathbin{\rm XOR} z_{i-1}\mathbin{\rm XOR}(z_i z_{i+1})\), and \(w\) advances by reading \(w(i+2)\). Each good center labels its wave by the adjusted phase \(\phi\) in \(w(i+2t+\phi)\). The five length-three words of \(w\) are distinct. Thus good centers at horizontal distance at most two force equal adjusted phases. A five-bit good window determines the next central three bits, so the two diagonal steps \((\Delta x,\Delta t)=(\pm1,1)\) also lock phase: all three determined bits are covered by the later good window.

The exact local test enlarges this by one asymmetric offset \((2,1)\) and its inverse. The finite lock neighborhood \(K\), including the origin, has the rows
\[
\begin{array}{c|c}
 \Delta t& \Delta x\\\hline
 -1 & -2,-1,0,1\\
 0 & -2,-1,0,1,2\\
 1 & -1,0,1,2
\end{array}
\]
and contains the \(3\times3\) square \(M\). The replay checks the compatibility claim directly: evolve the finite cone of the later window from each initial word, require both windows to be good, compare their adjusted phases. It also exhibits phase-incompatible pairs for every other tested offset with \(0\le\Delta t\le3,\ |\Delta x|\le4\); no more distant maximality is claimed.

## Separating the minority phase

Choose a completely good row and column, which exist by \(B<\min(n,h)\). They lie in a common component of good \(K\)-adjacent centers. As in the previous result, traversing those two loops forces \(5\mid n,h\), so the main component's phase is well defined on the torus.

Let \(A\) consist of all good centers outside that component, cutting the torus along the good row and column. Such centers cannot be one row away from the clean row or one or two columns away from the clean column: a step in \(K\) would connect them directly. Hence \(A+K\) can be computed in an integer rectangle with no wrapping across its cuts, and every point of \((A+K)\setminus A\) is bad. In particular \(B\ge |A+K|-|A|\).

If \(A\) is nonempty with \(r\) occupied rows and \(c\) occupied columns, horizontal dilation by \(\{-1,0,1\}\) adds at least two points per occupied row and adds at least two columns overall. Vertical dilation then adds at least two points per occupied enlarged column. Thus
\[
 |A+K|-|A|\ \ge |A+M|-|A|
 \ \ge 2(r+c)+4 \ \ge 4\sqrt{|A|}+4.
\]
Also, for any finite nonempty sets in the integer lattice, the sumset has size at least the sum of the cardinalities minus one: use the translate of the first set by the lexicographically least member of the second and then the translates of the greatest member of the first by all remaining members of the second. Here \(|K|=13\), so nonempty \(A\) needs at least 12 bad sites. All mismatches with the main wave occur in \(A\) or at bad centers, yielding the bounds.

Three ingredients stay distinct: [Euclid's exact defect identity](https://github.com/eliottcassidy2000/math/commit/ccf537526b499da4c14f721054670f04a62b8cad) controls the deficit in space-time, [the weighted defect cover](https://github.com/eliottcassidy2000/math/commit/dfbe0ae8134ba228a650024baec25cd07b507072) controls the number of bad centers, and [the two-dimensional chart separation principle](https://github.com/eliottcassidy2000/math/commit/e94b775e74f731105d9295a7dba412c56d3a7b4f) suggests separating compatibility of boundary contacts from how many pieces they can isolate. The new step is larger phase connectivity and dilation, not a new minimum density theorem.


## Robust form for a noisy update table

[Shannon's concurrent clean-line result](https://github.com/eliottcassidy2000/math/commit/3bea33c1ecbbc35efe8856e8f86e74acee4735da) is stronger on a **noiseless periodic orbit**: a completely good row alone makes the whole orbit a honeycomb by forward determinism. In particular the noiseless sparse hypothesis above cannot contain a non-honeycomb orbit. The geometric estimate gives a nontrivial robust statement when some updates fail.

For an arbitrary binary torus table let \(E\) be the number of space-time cells whose value disagrees with the Rule 30 prediction from the row before. Call a center unusable if its five-window is bad, or any one of its five bits is an erroneous update from the preceding row. Their number \(D\) is at most \(B+5E\). Any two usable centers at a lock offset still agree in adjusted phase: a one-step pair comparison uses only the observed correct updates at the later center's five sites. The island argument therefore applies with \(D\) replacing \(B\). If \(D<\min(n,h)\), the table differs from one wave at most by \(D+\lfloor\max(D-4,0)^2/16\rfloor\), or just \(D\) for \(D<12\).

There is also a defect-only bound on \(D\). Nemenyi's width-13 forward certificate can fail to describe the observed rows only if there is an error somewhere in its rows of widths 11, 9, 7. Thus their charging argument gives \(B\le4(N_{010}+3N_{111})+27E\). If \(Z\) is the observed number of ones in the zero-indicator, \(Z_{\rm pred}\) its number from the one-step predictions, and \(\delta=Z/(nh)-2/5\), then
\[
  N_{010}+3N_{111}=2Z_{\rm pred}+3Z-2nh\le5\delta nh+2E.
\]
Indeed in each initial row with \(s\) ones, \(P\) adjacent pairs of ones, and \(T\) adjacent triples, the prediction has \(n-s-P+2T\) ones and the defect count is \(s-2P+4T\). This also handles wrap multiplicities on small tori. Hence \(D\le20\delta nh+40E\). This robustness claim does not assume the noisy table lies on a periodic orbit of the noiseless dynamics.

### Exact replay

36 relative offsets with 37,152 initial-word cases; 65,535 shape checks for the two dilation inequalities on every nonempty \(4\times4\) subset. The dilation argument itself is all-order.

```js
const w=i=>+(((i%5)+5)%5<2),seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const words=new Map(seq(5,p=>[seq(5,i=>w(p+i-2)).join(""),p]));
function honest(dt,dx){
 const l=Math.min(-2,dx-2-dt),r=Math.max(2,dx+2+dt),n=r-l+1;
 let matched=0,bad=0;
 for(let m=0;m<2**n;m++){
  let a=seq(n,i=>m>>i&1),p=words.get(a.slice(-2-l,3-l).join(""));
  if(p===undefined)continue;
  for(let j=0;j<dt;j++)a=a.slice(1,-1).map((x,i)=>1^a[i]^(x&a[i+2]));
  const q=words.get(a.slice(dx-2-l-dt,dx+3-l-dt).join(""));
  if(q===undefined)continue;matched++;
  if((p+dx+2*dt-q+20)%5)bad++;
 }
 return [dt,dx,n,matched,bad];
}
let wordsChecked=0;
for(let t=0;t<=3;t++)for(let x=-4;x<=4;x++){
 const [dt,dx,n,y,b]=honest(t,x), expected=t===0?Math.abs(x)<=2:t===1?x>=-1&&x<=2:false;
 if((b===0)!==expected||!y)throw Error([t,x,y,b]);
 wordsChecked+=2**n;
}
const K=seq(5,i=>[i-2,0]).concat(seq(4,i=>[i-1,1]),seq(4,i=>[i-2,-1]));
const M=seq(9,i=>[(i%3)-1,Math.floor(i/3)-1]);
let shapes=0;
for(let m=1;m<2**16;m++){
 const A=seq(16,i=>i).filter(i=>m>>i&1).map(i=>[i%4,Math.floor(i/4)]);
 const mink=S=>new Set(A.flatMap(([x,y])=>S.map(([u,v])=>[x+u,y+v].join()))).size;
 const cols=new Set(A.map(x=>x[0])).size,rows=new Set(A.map(x=>x[1])).size;
 if(mink(K)-A.length<12||mink(M)-A.length<2*(cols+rows)+4)throw Error(m);
 shapes++;
}
console.log(wordsChecked,shapes);
```
