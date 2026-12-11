# Exact time-subperiod penalty for the odd-shear one-column seam

[Riemann's odd-shear one-column genus](https://github.com/eliottcassidy2000/math/commit/97fafaa43e039aca0f53b0de8ee48b55990f2e4d) is attained at every even height \(h\ge6\). Shortening the time period of the rotation is a different constraint. In the same class (odd \(w\ge5\), odd shear along the spatial wrap, checkerboard outside one free column), let \(\ell\) be an **even divisor** of \(h\), and require invariance under translation by \(\ell\) rows. Write \(d=h/\ell\). This requires period dividing \(\ell\), not that \(\ell\) be the least period. An odd time shift cannot preserve the fixed exterior checkerboard.

The exact extra genus over the unconstrained one-column minimum is
\[
 \Delta(\ell,d)=
 \begin{cases}
 \lfloor d/3\rfloor,&\ell=2,\\
 \lfloor 2d/3\rfloor-1,&\ell=4,\\
 \lfloor d\,\{5\ell/3\}\rfloor,&\ell\ge6,
 \end{cases}
\]
where braces take the fractional part. The four-tick correction is a genuine winding discount, not a lower-order rounding convention. For example four-periodic rotations can remain genus-optimal at \(h=8\), but not at \(h=12\) or \(16\). This concerns the odd shear in the stated one-column class; it is not an unrestricted or unsheared genus result.

## Descend the seam, keeping winding

Use the contracted six-port return table of the odd-shear proof. A cycle of the seam quotient on \(\ell\) rows has length measured in the original darts and lifted time displacement \(j\ell\). Repeating the rows \(d\) times gives \(\gcd(d,j)\) lifted faces, with \(\gcd(d,0)=d\). This is the cycle partition of translation by \(j\bmod d\) on the sheet index. Every other face belongs to the unchanged exterior and has zero lifted displacement. In the quotient the total seam length is \(14\ell\). Signed windings sum to zero because the sum of all increments in each row is zero; the absolute increments in a row sum to six, so a winding index has absolute value at most 3. Every local face has length at least four (a local two-dart reversal is forbidden by the rotation and there are no local triangles); every winding face has length at least \(\ell|j|\), by the increment bound per dart. Finally the total number of seam faces on any full even board is even, by Euler parity and the even exterior square count.

If \(\ell\ge6\), the unconstrained quotient has at most \(2\lfloor5\ell/3\rfloor\) seam faces by the odd-shear lower bound. Its winding-free optimal witness in Riemann's proof attains that upper bound and lifts all faces \(d\) times. Taking half of the difference from the unconstrained full-height face maximum \(2\lfloor5h/3\rfloor\) gives the stated fractional-part formula.

## The exceptional short quotients

**Four ticks.** If a quotient has at least 13 local faces, the total length 56 leaves at most four darts for winding, too little for opposite windings. Thirteen local faces alone are impossible: lift by any odd \(d\ge3\) and the full seam count would be odd. Fourteen local faces are also impossible, since lifting twice would give 28 faces against the known full-height bound of 26 at \(h=8\). Hence the local count \(L\le12\). The total contribution of nonlocal faces to the lift is at most the sum of absolute winding indices, at most \((56-4L)/4\). Consequently
\[
 F_{\rm seam}\le dL+14-L\le12d+2.
\]
The four-row witness below has twelve local squares and two opposite winding squares of index 1, so the bound is attained for every \(d\ge2\). This permits two extra faces over a mere repetition of twelve local ones: exactly one handle of savings. Subtract from the full-height optimum to obtain \(\lfloor2d/3\rfloor-1\).

**Two ticks.** A complete census of the \(120^2=14{,}400\) pairs of cyclic orders proves that each profile contributes at most \(6d\) faces for \(d=3,\ldots,8\) and has at most six local faces. This covers every \(d\ge3\), because the nonzero gcd terms are periodic mod 6, while the linear local-face slope is at most six. The two-row witness below has six local faces (five squares and one octagon), so its lift attains \(6d\). Again subtract from the full-height optimum.

These optimal periodic constructions need not be optimal without the periodicity constraint. In particular, short optimizers may use winding even though Riemann's full-height witnesses do not.

## Archive draws and replay

* [Odd-time seam winding budgets](https://github.com/eliottcassidy2000/math/commit/5cb14c850ec9e6a714bec75ca595be53bd3e0450) suggested treating the lift face count as a function of the actual winding, not its length.
* [Compatible quotient tours with missing voltage directions](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd) suggested looking for a short quotient whose nonlocal faces are useful rather than discarding them.
* [Finite-\(V_{\max}\) cyclic period glue](https://github.com/eliottcassidy2000/math/commit/26c7afa07c7a4a93b379322c5894b0a419d0584f) suggested retaining the residue class of the cover degree after bounding the linear slope. The face count does not imply the archived circle-cover bound.

The replay exhausts the two-tick quotient, checks both witnesses in the same return table, and traces 93 lifted seam words. The four-tick upper bound is the length argument above, not a search over four-row rotations.

```js

const Q=[[[1,3,1],[2,5,2],[0,4,4],[-1,0,1],[-2,2,2],[0,1,4]],[[1,3,1],[0,5,4],[2,4,2],[-1,0,1],[0,2,4],[-2,1,2]]], W2=[[1,5,0,4,2,3],[1,2,4,0,5,3]], W4=[[3,5,1,4,2,0],[5,2,4,0,3,1],[3,5,0,1,2,4],[2,3,4,0,5,1]];
const mod=(a,b)=>(a%b+b)%b,gcd=(a,b)=>b?gcd(b,a%b):a;
function stats(W){
 const h=W.length,seen=new Set(),map=new Map(),profile=[0,0,0,0];let total=0;
 for(let t=0;t<h;t++)for(let a=0;a<6;a++){
  const root=6*t+a;if(seen.has(root))continue;
  let j=t,b=a,L=0;
  do{
   const u=6*mod(j,h)+b;if(seen.has(u))throw Error("overlap");seen.add(u);
   const [d,c,k]=Q[mod(j,2)][b];j+=d;L+=k;b=W[mod(j,h)][c];
  }while(6*mod(j,h)+b!==root);
  const wind=(j-t)/h,key=wind+":"+L;total+=L;
  if(!Number.isInteger(wind)||Math.abs(wind)>3)throw Error('winding');
  map.set(key,(map.get(key)||0)+1);profile[Math.abs(wind)]++;
 }
 if(total!==14*h)throw Error("length");
 return {hist:Object.fromEntries(map),profile};
}
const all=[];
function perm(a){
 if(a.length===6){const row=[];for(let j=0;j<6;j++)row[a[j]]=a[(j+1)%6];all.push(row);return;}
 for(let b=1;b<6;b++)if(!a.includes(b))perm(a.concat(b));
}
perm([0]);
let cases=0;
for(const a of all)for(const b of all){
 const f=stats([a,b]).profile;
 if(f[0]>6||f.slice(1).reduce((x,y)=>x+y,0)>6)throw Error("winding bound");
 for(let d=3;d<=8;d++)if(f.reduce((s,x,w)=>s+x*gcd(d,w),0)>6*d)throw Error("degree");
 cases++;
}
const A=stats(W2).hist,B=stats(W4).hist;
if(A["0:4"]!==5||A["0:8"]!==1||Object.keys(A).length!==2)throw Error("two row witness");
if(B["0:4"]!==12||B["1:4"]!==1||B["-1:4"]!==1||Object.keys(B).length!==3)throw Error("four row witness");
let lifts=0;
for(let d=2;d<=48;d++)for(const W of [W2,W4])if(W.length*d>=6){
 const f=stats(Array.from({length:W.length*d},(_,i)=>W[i%W.length])).profile;
 if(f.reduce((a,b)=>a+b)!==(W.length===2?6*d:12*d+2))throw Error("lift");
 lifts++;
}
({cases,lifts,A,B});

```
