# The repaired Pell torus realizes every Eisenstein unit direction

The [reordered Pell torus](https://github.com/eliottcassidy2000/math/commit/f1b14871) was designed to be injective and to retain the marked diagonals. Its **full** induced unit-distance graph has exactly three colors, including all extra contacts. Moreover, every possible unit vector in the scaled Eisenstein lattice is realized as a difference of two torus vertices. The number of edges in the repaired even-Pell family is
\[
                  2m^2+2k^2+O(k),\qquad m=2k+2.
\]
The full directions are not determined by their axial or diagonal labels. For example at \(k=70226\) there are 162 directed unit vectors and they all occur. These are results for the constructed graphs, not a new lower bound on the chromatic number of the plane.

## 1. Exact bounded-band formula and coloring

Use \(k^2-3b^2=1\), \(b>0\), and \(\omega=e^{i\pi/3}\), and write factor vertices as \((s+i\sqrt3\,bt)/k\). Put \(Q(X,Y)=X^2+XY+Y^2\). The displacement between two torus vertices, written in the basis \((1,\omega)/k\), is
\[
 X=s-bt-2bt',\qquad Y=s'+2bt+bt',
\]
where \((s,t),(s',t')\) are the ordered differences in the two walks. (Use \(i\sqrt3=2\omega-1\), \(\omega^2=\omega-1\).) It has length one exactly when \(Q(X,Y)=k^2\). In particular
\[
 (X-Y)^2\equiv k^2=1\bmod3.
\]
Color a vertex by its unscaled Eisenstein coordinate difference modulo 3, or simply by \(s_{\mathrm{vertex}}-s'_{\mathrm{vertex}}\bmod3\). This works for **any** placement in \(k^{-1}\mathbb Z[\omega]\) when \(3\nmid k\), not just for the designated contacts. Two short steps of the same type in the two factors and their retained diagonal give a triangle; hence the repaired graphs require three colors.

Let \(D_A(s,t)\) and \(D_B(s,t)\) count ordered differences in the two walks, with zero included. The exact edge count is
\[
 \frac12\sum_{Q(X,Y)=k^2}\ \sum_{\substack{(t,t')\in\mathbb Z^2\\
               |t+2t'|,\ |2t+t'|\le5}}
 D_A\bigl(X+b(t+2t'),t\bigr)\,
 D_B\bigl(Y-b(2t+t'),t'\bigr).
\]
Indeed \(|s|,|s'|\le2k\), while \(|X|,|Y|\le2k/\sqrt3\) on the norm ellipse. For \(k\ge26\), \((2+2/\sqrt3)k/b<6\); the expressions in the inner sum are integers, and those bounds imply \(|t|,|t'|\le5\). Injectivity of the torus coordinates makes this an exact number of oriented edges divided by two.

Every odd prime dividing \(k\) splits in the Eisenstein ring: from the Pell equation, \(-3b^2\equiv1\) at that prime, so the discriminant \(-3\) of the Eisenstein quadratic is a square, and 3 itself cannot divide \(k\). For even \(k\), the Pell equation also gives \(v_2(k)=1\). Thus the norm ellipse has \(6d((k/2)^2)\) integral solutions for even \(k\), by the [same Eisenstein divisor count as for the grouped non-Pell torus](https://github.com/eliottcassidy2000/math/commit/1d5d3b25). Here \(d(\cdot)\) denotes the divisor function. Individual multiplicities are obtained from pairs of runs: intersect the allowed abscissa intervals after translating by the requested difference; the height equation is affine on the intersection. If its slope is nonzero there is at most one point, otherwise count the entire compatible interval.

## 2. Every directed norm vector actually occurs

For the large repaired construction use the rounded template \(A\) and grouped walk \(B\). Every norm vector has \(X,Y\) even (the norm is odd on every nonzero binary pair), and \(b\) is odd. Thus \(s\equiv t,\ s'\equiv t'\bmod2\) automatically for the displaced formulas above.

In \(A\), use the consecutive negative and positive runs of template lengths 99 and 109 (the valley at scaled abscissa 221). From their lengths after rounding, for all \(k\ge362\) both runs have at least \(k/4+1\) steps. If the two vertices are at distances \(a,c\) on either side of the valley, the resulting difference is \((a+c,c-a)\). So every \(|s|\le k/2\) with \(|t|\le1\) and the appropriate parity occurs, using reversed differences for negative \(s\). The peak in \(B\) between its two long runs similarly supplies every \((s',0)\) of even \(|s'|\le2k\) and every \((s',\pm1)\) of odd \(|s'|\le2k-1\).

By symmetry assume \(X\ge0\).
 
| Range of \(X\) | Choice \((t,t')\) | Factor differences in the bounded bands |
|---|---|---|
| \(0\le X\le k/2\) | \((0,0)\) | \(s=X,\ s'=Y\) |
| \(k/2<X\le k\) | \((-1,0)\) | \(s=X-b,\ s'=Y+2b\) |
| \(k<X\le2k/\sqrt3\) | \((0,-1)\) | \(s=X-2b,\ s'=Y+b\) |

In the middle range \(|X-b|\le k/2\), and \(Y\le3k/4\) because \(Q(k/2,3k/4)>k^2\); also \(Y\ge-2k/\sqrt3\). With \(b<k/\sqrt3\) these imply \(|s'|\le2k\). In the last range \(|X-2b|\le k/2\) and \(|s'|\le\sqrt3 k<2k-1\). Thus the two walks realize the requested differences in each case. The \(k=26\) words are verified by the finite replay. The useful reduction is a choice of height strip rather than needing the first walk to supply every horizontal chord. This parallels the [two-index box transfer](https://github.com/eliottcassidy2000/math/commit/68b1b2a05c79d2b55331faf73eeb7600e704d51c): fixing a desired output does not mean fixing the same input strip throughout the output space.

## 3. The linear error bound on the edge count

Call an edge **standard** for this count if one difference is zero and the other is a unit, or if the two factor differences are opposite unit steps of the same type (short \(+\), short \(-\), or horizontal). This includes chord copies of the same unit step, not just original marked edges.

There are \(k+O(1)\) positive short unit differences of each type in \(A\), and \(O(1)\) positive horizontal unit differences; \(B\) has \(k,k,3\). To see the assertions for \(A\), a pair of opposite-slope runs contributes at most one realization for each fixed difference. Two parallel runs of the same short sign have distinct scaled intercepts in the [template table](https://github.com/eliottcassidy2000/math/commit/f1b14871), so for large \(k\) they cannot make any additional short unit difference. For a horizontal difference of magnitude \(k\), the only matching scaled parallel intercepts differ by 362 and occur in the two consecutive same-sign run pairs separated by the zero steps. In either such pair the two height intervals meet at most at the common height of that zero, so each contributes at most one. Within a single run the only length-one differences are the original short steps. Thus the axial standard count is \(m(4k+O(1))\), and the mixed standard count is \(2k^2+O(k)\).

Now consider any difference represented by a pair of positive-length parallel runs in each factor. There is only one true run per sign in \(B\), so \(s'=\pm t'\). Suppose nonstandard edges of this kind occur for an unbounded subsequence of \(k\). Pass to a subsequence where \(t,t',s'\) and the pair of runs in \(A\) are fixed (the height strip is bounded). The parallel height equation and rounding give \(s/k\to c\in\mathbb Q\). The unit equation in real and imaginary coordinates is
\[
 (2s+s'-3bt')^2+3\big[b(2t+t')+s'\big]^2=4k^2.
\]
Dividing by \(k^2\) gives \((2c-\sqrt3\,t')^2+(2t+t')^2=4\). If \(t'=0\), then \(s'=0\), so the edge is axial and standard. Otherwise irrationality forces \(c=0\), and then \(t'=\pm1,\ D=2t+t'=\pm1\). Here \(s'=\pm1\), and the exact squared equation simplifies to
\[
 (2s+s'-3bt')^2=(3b-Ds')^2.
\]
Since \(s/k\to0\), its sign is \(-t'\) for large \(k\), giving \(s=s'(t'D-1)/2\). If \(D=t'\), then \(t=s=0\); otherwise \(t=-t'\) and \(s=-s'\). Both are standard, contradiction.

For nonstandard contacts, therefore, at least one factor has only singleton or opposite-slope run-pair realizations, of uniformly bounded total multiplicity. Those for which neither factor uses a parallel pair contribute \(O(d((k/2)^2))=O(k)\). For those involving parallel runs in only one factor, each height pair and each such parallel run pair fixes the horizontal coordinate there, by the affine height equation with slope \(\pm1\). The unit equation is then quadratic in the remaining horizontal coordinate, giving at most two possibilities. So only a bounded number of these terms occur, each \(O(k)\) (for a fixed difference in a set of \(m\) factor vertices, there are at most \(m\) ordered realizations). This proves the overall \(O(k)\) error.

## Replay

The table reports **all** edges of the full induced graph and includes signed directions, not just directions modulo sign. The finite \(k=26\) words and the scaled-rounding rule are exactly those of the repaired construction.

| \(k\) | Full edges | Directed norm vectors | Directed vectors realized |
|---:|---:|---:|---:|
| 26 | 9,894 | 18 | 18 |
| 362 | 1,319,321 | 18 | 18 |
| 5,042 | 254,338,742 | 18 | 18 |
| 70,226 | 49,318,598,718 | 162 | 162 |
| 978,122 | 9,567,249,943,862 | 18 | 18 |

```js
const templ=[[49,1],[3,-1],[70,1],[99,-1],[109,1],[0,0],[85,1],[161,-1],[0,0],[21,-1],[49,1],[78,-1]];
function round(k){const v={1:0,"-1":0};return templ.map(([n,p])=>{if(!p)return [0,0];const a=v[p];v[p]+=n;return [Math.floor(k*v[p]/362)-Math.floor(k*a/362),p];});}
function walk(k,steps){let x=0,y=0,m=0;const runs=[];for(const [n,p] of steps){
 if(p===0){runs.push([x,x,1,y-x]);x-=k;m++;}
 else {runs.push([x,x+n-1,p,y-p*x]);x+=n;y+=p*n;m+=n;}
}if(x||y||m!==2*k+2)throw ["walk",k,x,y,m];return runs;}
function diff(runs,s,t){let ways=0;
 for(const [a,b,p,c] of runs)for(const [d,e,q,f] of runs){
  const l=Math.max(a,d+s),r=Math.min(b,e+s);if(l>r)continue;
  const h=t-c+f-q*s;if(p===q){if(h===0)ways+=r-l+1;}
  else{const x=h/(p-q);if(Number.isInteger(x)&&l<=x&&x<=r)ways++;}
 }return ways;
}
const smallA=[[15,1],[7,-1],[1,1],[0,0],[5,-1],[1,1],[0,0],[7,-1],[9,1],[7,-1]];
const smallB=[[14,1],[0,0],[12,-1],[8,1],[0,0],[1,-1],[4,1],[13,-1]];
function table(k,b,A,B){let twice=0,reps=0,dir=0;
 const m=2*k+2;
 if(k*k-3*b*b!==1||diff(A,0,0)!==m||diff(B,0,0)!==m)throw ["injective walk",k];
 for(let x=-Math.floor(2*k/Math.sqrt(3));x<=Math.floor(2*k/Math.sqrt(3));x++){
  const z=Math.sqrt(4*k*k-3*x*x);if(!Number.isInteger(z))continue;
  for(const q of new Set([z,-z])){
   const y=(q-x)/2;if(!Number.isInteger(y))continue;reps++;let mult=0;
   if((x-y)%3===0)throw ["color",k,x,y];
   for(let t=-5;t<=5;t++)for(let v=-5;v<=5;v++){
    if(Math.abs(t+2*v)>5||Math.abs(2*t+v)>5)continue;
    mult+=diff(A,x+b*(t+2*v),t)*diff(B,y-b*(2*t+v),v);
   }twice+=mult;if(mult)dir++;
  }
 }
 return {k,b,edges:twice/2,directedNormVectors:reps,directedRealized:dir,extra:twice/2-(2*m*m+2*k*k+4),unitA:[[1,1],[1,-1],[k,0]].map(([s,t])=>diff(A,s,t))};
}
const out=[table(26,15,walk(26,smallA),walk(26,smallB))];
for(const [k,b] of [[362,209],[5042,2911],[70226,40545],[978122,564719]])out.push(table(k,b,walk(k,round(k)),walk(k,[[k,1],[k,-1],[0,0],[0,0]])));
for(const row of out)if(row.directedNormVectors!==row.directedRealized)throw row;
const k0=26,b0=15;
const verts=R=>R.flatMap(([lo,hi,p,c])=>Array.from({length:hi-lo+1},(_,i)=>[lo+i,p*(lo+i)+c]));
const VA=verts(walk(k0,smallA)),VB=verts(walk(k0,smallB));
const planar=VA.flatMap(([s,t])=>VB.map(([v,w])=>[s-b0*(t+2*w),v+b0*(2*t+w)]));
if(new Set(planar.map(x=>x.join(","))).size!==planar.length)throw "placement";
let brute=0;
for(let i=0;i<planar.length;i++)for(let j=0;j<i;j++){
 const x=planar[i][0]-planar[j][0],y=planar[i][1]-planar[j][1];
 if(x*x+x*y+y*y===k0*k0)brute++;
}
if(brute!==out[0].edges)throw ["brute",brute,out[0]];
console.table(out);
```
