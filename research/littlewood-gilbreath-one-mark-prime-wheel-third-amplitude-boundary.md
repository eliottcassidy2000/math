# A third amplitude removes the one-mark Pascal wheel's width doubling

Use the [one-mark Pascal wheel](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md): width \(b=Rk\) with powers of two \(R,k\ge2\), one marked gap in each \(R\)-period, and normalized filler 1 around it. An amplitude is legal at odd prime \(p\) if some starting residue makes the full block miss zero. Use the same mask for every amplitude but allow separate starts. Let \(j\) and \(r=R-1-j\) be the two filler lengths at the ends of a period.

**Exact three-letter threshold.** The mask supports at least three distinct marked steps modulo \(p\) precisely when

* \(R+k\le p-1\), at any allowed offset; or
* \(k=2,\ R=p-1\), and \(\min(j,r)\ge2\).

For \(p\ge5\), the largest one-mark dyadic width for three amplitudes is consequently exactly
\[
W(p)=\max\{Rk :\ R,k\text{ powers of two at least }2,\ R+k\le p-1\}.
\]
In particular the one-mark examples doubling the two-letter width at **47, 127, 191** do not admit a third letter at that doubled width. The result does not assume or prove that an arbitrary Pascal mask is one-mark optimal.

## Proof by the two endpoint runs

Let \(\delta\) be the return of one period. It runs through all residues as the marked step varies. The internal seams contribute the \(k-1\) intervals \(n\delta+[-r,j]\) for \(1\le n<k\). The initial and terminal intervals are \([0,j]\) and \(k\delta+[-r,0]\).

If \(R+k\le p-1\), the returns \(0,1,-1\) are legal. The return-zero footprint is the single length-\(R\) interval. At return \(+1\) the union has length \(R+k-2\) if \(jr>0\), otherwise \(R+k-1\). At return \(-1\) it is \([-k-r,j]\), of length \(R+k\). These are ordinary integer intervals before reducing mod \(p\).

If \(R+k>p+1\), the internal seam union alone is full for any nonzero return: an interval of length \(R\), added to \(k-1\) distinct consecutive points of a nonzero cyclic progression, has size at least \(\min(p,R+k-2)\) by the elementary interval growth bound (or Cauchy–Davenport). If \(k-1\ge p\) the conclusion holds directly. The intermediate equality \(R+k=p\) cannot occur since \(R+k\) is even.

At \(R+k=p+1,\ k\ge4\), if any residue is missed by the internal seams, the \(k-1\) starting points avoid a forbidden interval of length \(R\) and must fill its complement, a cyclic interval of length \(k-1\). A cyclic interval of length between 2 and \(p-2\) meets its translate in all but one position only at shifts \(\pm1\), as is seen by inspecting both ends (or the shorter complementary interval). Consecutive starts of the progression give this overlap, so the only candidates are \(\delta=\pm1\). The terminal and leading runs always kill \(-1\), and kill \(+1\) when either end has no fillers. Thus the legal set of returns there is exactly \(\{0,1\}\) at an interior offset and \(\{0\}\) at an end. The \(R=2,\ k=p-1\) case also follows directly: \(k+1=p\) boundary points alone kill nonzero returns.

If \(k=2\) and \(R=p-1\), the single interior interval leaves precisely the residue \(\delta+j+1\). The initial and terminal intervals both avoid that residue exactly when \(\delta\in\{0,\ldots,\min(j,r)\}\). This gives an exceptional maximum of \(R/2\) letters at the most centrally placed mark. It never improves \(W(p)\): at \(p=5\) it gives only two letters, and for an odd prime of the form \(p=R+1\) with \(R\ge8\), the balanced pair \(R/2,R/2\) gives width \(R^2/4\ge2R\) within \(W(p)\).

The extra letter therefore removes the width bonus, rather than merely costing one more visited cell. The conclusion is about synthetic positive-gap residue blocks on a single wheel. It says nothing about the realization by consecutive primes or the left edge originating at 2.

## Replay: 15,738 marked single-period layouts through p=131

```js
const isp=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true};
let count=0;
for(let p=3;p<=131;p+=2)if(isp(p))for(let R=2;R<=p+1;R*=2)for(let k=2;k<=p+1;k*=2)for(let j=0;j<R;j++){
 if(R*k>2*p*p)continue;
 let legal=[];
 for(let d=0;d<p;d++){
  let x=0,S=new Set([0]);
  for(let i=0;i<R*k&&S.size<p;i++){x=(x+(i%R===j?d:1))%p;S.add(x);}
  if(S.size<p)legal.push((d+R-1)%p);
 }
 const r=R-1-j;
 const has3=R+k<=p-1||(k===2&&R===p-1&&Math.min(j,r)>=2);
 if((legal.length>=3)!==has3)throw Error([p,R,k,j,legal]);
 if(k===2&&R===p-1&&legal.length!==Math.min(j,r)+1)throw Error("two-period formula");
 if(k>=4&&R+k===p+1){
  const expected=j&&r?[0,1]:[0];
  if(legal.sort((a,b)=>a-b).join()!==expected.join())throw Error("frontier formula");
 }
 count++;
}
if(count!==15738)throw Error(count);
```
