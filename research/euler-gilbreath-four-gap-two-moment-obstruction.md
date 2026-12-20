# The first genuine five-label collision in the two-moment Gilbreath host

The [three-gap near-quadratic host](https://github.com/eliottcassidy2000/math/blob/71c203ba4c029b75f29a0455191c3246e2f16b5d/research/shannon-gilbreath-three-gap-near-quadratic-admissible-host.md) uses packed linear and quadratic moments, then removes a few fixed weighted progressions on three labels. At four gaps, the same mechanism runs into a signed collision that persists even after removing every three-label convex relation with weights at most eight.

Take the ordered labels

    t=(0,1,61,66,75),       c=(1,−1,−2,3,−1).

Then Σc_i=Σc_i t_i=Σc_i t_i²=0, with all five labels used. If x(t)=100p t+[t²]_p and p>7500, the gap inequalities below are strictly unchanged from those for t, and Σc_i x(t_i)=0 because all the square residues are the actual squares. Thus the collision holds for every prime p>7500, including the progression used in the three-gap construction. This exhibits an obstruction for the packed map with these labels; it does not say an eventual Behrend thinning must contain them.

## Why the collision is a real cell equality

For the original labels the four gaps are (1,60,5,9), so the first difference row is (59,55,4), and the second is (4,51). Let the transformed four gaps be g0,g1,g2,g3. Since the leading digit dominates every gap comparison, in that same sign chamber the third cell of the first difference row is g3−g2, and the first cell of the second difference row is (g1−g0)−(g1−g2)=g2−g0. Their difference is

    2g2−g0−g3 = x0−x1−2x2+3x3−x4 = Σc_i x_i.

These are actual absolute-difference cells, not a collision that exists only in a formal sign choice. For the model x=100pt+t², the common value is 400p+634. Indeed g2−g0=400p+(66²−61²)−1=400p+634, and g3−g2 agrees.

## The face that survives three-label filtering

For each ordered triple i<j<k among these labels, reduce the pair of positive distances (t_j−t_i,t_k−t_j) by their gcd. Their list is

    (1,60), (1,65), (1,74), (61,5), (61,14),
    (22,3), (12,1), (30,7), (65,9), (5,9).

At least one entry always exceeds eight. Therefore none of the weighted convex progressions with both gap coefficients at most eight is present. The single five-label relation has two positive and three negative coefficients; the equal pair-distance obstruction in the three-gap proof no longer describes the moment relation.

A complete formal stencil replay (including sign chambers that may not occur) gives **123 distinct normalized forms** at four gaps, versus 23 at three gaps. There are 55 all-five-label forms, of which 54 split 2 versus 3 in sign and one splits 1 versus 4. The latter is (1,1,−4,1,1), immediately excluded by strictly convex moment reasoning whenever one works with exact real moments. The explicit collision above shows why the remaining list cannot simply be charged to bounded three-label progressions without another statistic or a tailored selection theorem.

```js
function forms(m){const v=(i)=>Array.from({length:m+1},(_,j)=>j===i?-1:j===i+1?1:0), sub=(a,b)=>a.map((x,i)=>x-b[i]);const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);const F=new Map();function walk(row,prev){const cells=[...prev,...row];if(row.length===1){for(let i=0;i<cells.length;i++)for(let j=-1;j<i;j++){let c=j<0?cells[i]:sub(cells[i],cells[j]);if(!c.some(Boolean))continue;const d=c.reduce(gcd,0)*Math.sign(c.find(Boolean));c=c.map(x=>x/d);F.set(c.join(','),c);}return;}for(let s=0;s<1<<(row.length-1);s++){let x=row.slice(1).map((b,i)=>sub(b,row[i]).map(a=>a*((s>>i&1)?1:-1)));walk(x,cells);}}walk(Array.from({length:m},(_,i)=>v(i)),[]);return [...F.values()];}
const F=forms(4),full=F.filter(x=>x.every(Boolean));
if(F.length!==123||full.length!==55||full.filter(x=>x.filter(y=>y>0).length===4).length!==1)throw Error("stencils");
const t=[0,1,61,66,75],c=[1,-1,-2,3,-1];
for(let j=0;j<=2;j++)if(c.reduce((s,x,i)=>s+x*t[i]**j,0)!==0)throw Error("moments");
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++)for(let a=1;a<=8;a++)for(let b=1;b<=8;b++)
 if(a*(t[j]-t[i])===b*(t[k]-t[j]))throw Error("weighted triple");
```

This is an obstruction to the stated host method, not a lower bound for the optimal four-gap span or a proof of the prime-2 wall.
