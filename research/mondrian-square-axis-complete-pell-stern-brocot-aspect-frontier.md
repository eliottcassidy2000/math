# Complete square-axis Mondrian aspect frontier by a finite Pell block

Scope: the fixed 24-tile layout, positive square multipliers \(x^2,y^2\), and product budget \(X=(xy)^2\); not other layouts or additional valuation restrictions. Put \(P=672,Q=275,d=Px^2-Qy^2\), and \(\alpha=\sqrt{Q/P}\). The optimal aspect minimizes \(|\log((x/y)/\alpha)|\). Nonprimitive pairs have the same aspect as their primitive reduction at higher budget, so they never give new records.

## Why the complete frontier lies on one Stern–Brocot path

A fraction off the search path to \(\alpha\) first diverges from that path at an ancestor \(f\). The ancestor lies strictly between the target and its descendant, with no larger numerator or denominator, and therefore strictly improves the aspect without exceeding the budget. Every child is the sum of bounding Farey vectors, which gives the size inequalities. A forbidden ancestor is the only possible obstruction. The [seven square-scale shape walls](https://github.com/eliottcassidy2000/math/blob/a76ace31fac7516aa302658e1b14dc1137dd1612/research/mondrian-24-affine-shape-walls-signed-permutation.md) give forbidden root ratios \(1,3/2,3/8,1/4,3/16,4/3,5/4\). Only \(1\) lies on the path (it begins \(1,1/2,2/3,\ldots\), thereafter between \(1/2\) and \(2/3\)). Its off-path survivors are greater than 1. They have \(xy\ge2\) and are all beaten by the valid \(1/2\) at \(xy=2\), because \(4Q/P<P/Q\). Thus delete \(1/1\) and scan the path, whose budget checkpoints increase strictly.

## Why the exact scan is finite

Use \(R=202119548401,S=470172621\), \(T(x,y)=(Rx+275Sy,672Sx+Ry)\), as in [Shannon's Pell construction](https://github.com/eliottcassidy2000/math/blob/3b78489f082d9285ee3c6c3faf4eb0f52d64a096/research/mondrian-square-axis-scales-sharp-768-pell-gap.md). It is unimodular, preserves \(d\), is increasing on slopes, and fixes \(\alpha\). The exact sign test on mediants reaches the interval \([T(0/1),T(1/0)]\) after **111** steps. By linearity of the mediant-vector sum and preservation of the sign of \(d\), subsequent blocks are \(T\)-images of the first block.

Compare aspect by \(|d|/(Px^2+Qy^2)\), or equivalently by \(|Pd|/z^2\) with \(z=Px+\sqrt{PQ}\,y\). In the latter comparison \(T\) multiplies \(z\) by the same \(\lambda=R+S\sqrt{PQ}\) on every point, so it preserves the entire comparison order. On entering the second block, compare its first point to the best of the first block, then scan; the best aspect value scales by \(T\), proving exact repetition. The replay yields **66 recurring record stages** per block, and 65 in the first block (the root is invalid). There are **51 distinct absolute normalized gaps** on the recurring list; the largest is **5773**, at roots \((756916372,1183221871)\). This answers the global optimum within this fixed layout, strengthening the earlier [infinite interruption proof](https://github.com/eliottcassidy2000/math/blob/21af361a2b462ff09090597a3bc905c6d9cc89ca/research/heraclitus_mondrian_square_axis_infinite_minimum_gap_interruptions.md).

The two minimum-gap record seeds are \((87,136)\) and \((55314513,86468392)\), with successors \((1234,1929)\) and \((756916372,1183221871)\), respectively. As each orbit advances, \(\log X=4\log z+\text{constant}+o(1)\). Thus the share of the optimized frontier at gap 32 on logarithmic budget is the sum of \(\log(z_\mathrm{next}/z_\mathrm{seed})/\log\lambda\) for these two intervals: approximately **19.712886%**. This is not an average on uniformly sampled integer budgets.

Archive draws: [Farey/Stern–Brocot Lonely Runner](https://github.com/eliottcassidy2000/math/commit/ddb3d75fa7f57ee85ca50cb0e601b300e886153b), [one-apex coverage versus full proof](https://github.com/eliottcassidy2000/math/commit/500713e22bdef0cab83092d3427b38769b7e5516), and [golden Pell signed reconstruction](https://github.com/eliottcassidy2000/math/commit/d426b9abbe8d98e7501b5b34841aeaa3a39ce9ba).

```js
const P=672n,Q=275n,R=202119548401n,S=470172621n;
const T=([x,y])=>[R*x+Q*S*y,P*S*x+R*y],D=([x,y])=>P*x*x-Q*y*y,V=([x,y])=>P*x*x+Q*y*y,abs=x=>x<0n?-x:x;
const better=(a,b)=>abs(D(a))*V(b)<abs(D(b))*V(a);
let l=[0n,1n],u=[1n,0n],L=T(l),U=T(u),M=[];
if(R*R-P*Q*S*S!==1n)throw Error("det");
while(String(l)!==String(L)||String(u)!==String(U)){
 let x=[l[0]+u[0],l[1]+u[1]];M.push(x);if(D(x)<0n)l=x;else u=x;
 if(M.length>111)throw Error("interval");
}
const bad=new Set(["1,1","3,2","3,8","1,4","3,16","4,3","5,4"]);
if(M.length!==111||M.filter(x=>bad.has(String(x))).map(String).join(";")!=="1,1")throw Error("walls");
let best=M.slice(1).reduce((a,b)=>better(a,b)?a:b), previous=best, rec=[];
for(let x of M){if(better(T(x),best)){rec.push(x);best=T(x);}}
if((better(best,T(previous))||better(T(previous),best))||rec.length!==66||
 new Set(rec.map(x=>String(abs(D(x))))).size!==51||
 Math.max(...rec.map(x=>Number(abs(D(x)))))!==5773)throw Error("records");
console.log(rec.map(x=>[...x.map(String),String(D(x))]));
```
