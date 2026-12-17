# Perfect integer Mondrian squares of every tile count N ≥ 24 from one fixed panel

Start with [Slaughter's rational 24-piece panel](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv), normalize its axes separately, and add **one full-edge strip at a time**, alternating horizontal and vertical, starting horizontally. The pattern at every integer tile count N≥24 is a perfect square with rational coordinates, hence integer after scaling. No square tile and no congruent pair even after quarter-turn is introduced. In particular, N=25 needs side 110,880,000 in this marked construction. This is about the available piece counts, not about all integer side lengths or minimum side length.

The alternating-strip operation follows [Dalfó, Fiol, López and Martínez-Pérez, §5](https://arxiv.org/pdf/2007.09643), where the real-side construction starts with an irrational seven-piece seed. Here the new check is that **one fixed rational seed** avoids all the aspect collisions along the entire alternating spiral. The separate minimum-24 exclusion for integer rectangles is not derived from the construction.

## The invariant

At insertion j the strip has area 1/j of the normalized unit square. Shrink the old layout in the perpendicular direction by (j−1)/j, so every tile has area 1/j. Let x_N and y_N be the net horizontal and vertical scale of the seed. Their product is 24/N. The aspect R_N=x_N/y_N obeys
```
R_24 = 1,
R_N/R_(N−1) = N/(N−1) for odd N,
R_N/R_(N−1) = (N−1)/N for even N.
```
The even subsequence increases by factors (2j+1)^2/(2j(2j+2)); the odd subsequence decreases by factors 1−1/(2j+2)^2. Each odd value is greater than the adjacent even values, and the two limits agree since R_(2j+1)/R_(2j) tends to one. All aspects lie in [1,25/24].

**New strips versus the panel.** Every embedded panel side is at most (7/8) max(x_N,y_N), strictly below min(x_N,y_N) because (7/8)(25/24)<1. The side that was full-length when any strip was inserted remains at least min(x_N,y_N). Also min(x_N,y_N)^2≥24·24/(25N)>1/N, so this side is strictly the larger side of that strip. It cannot equal a panel long side.

**New strips versus each other.** In reverse insertion order their long sides are
```
1, (N−1)/N, (N−2)/(N−1),
((N−3)/(N−2))·((N−1)/N), ...
```
The two alternating product sequences strictly interlace. For either neighboring comparison, pair each factor with the factor one step to its left or right; the function i/(i+1) is strictly increasing, and an unpaired extra factor is less than one. Thus all long sides are distinct. All strip short sides are determined by area.

**Panel versus itself.** Its unrotated shapes remain distinct. A quarter-turn match, including a square tile, would require R_N=h_j/w_i for some seed widths and heights normalized to the unit square. Equal area makes this ratio symmetric in i,j. The coordinate list has only four forbidden aspects in [1,25/24]:
```
441/440, 3072/3025, 56/55, 128/125.
```
Exact rational comparisons place the first three strictly between consecutive even terms at N=26/28, 92/94, and 178/180, respectively; all odd terms are larger than the third since their common limit is at least R_180. The fourth lies strictly between odd terms N=173/175 and above every even term. For the latter, write the even factors as 1/(1−1/(2j+1)^2); their product is at most 1/(1−1/48)=48/47<128/125, by summing the telescoping upper bound 1/(4j(j+1)) from j=12. Thus none of the four forbidden aspects is reached. All collisions are accounted for.

The normalized seed's width and height denominators divide 4,435,200. Every later inserted strip or affine rescale adds a denominator dividing its insertion index, so 4,435,200·N!/24! is a simple explicit integer side, though clearing just the actual dimensions is much cheaper. For N=25 this gives 110,880,000.

## Exact coordinate and crossing replay

~~~js
const rows = [["1","0","0","768","11550"],["2","768","0","1280","6930"],["3","2048","0","14080","630"],["4","2048","630","1408","6300"],["5","3456","630","12672","700"],["6","3456","1330","1584","5600"],["7","5040","1330","11088","800"],["8","5040","2130","1848","4800"],["9","6888","2130","7700","1152"],["10","14588","2130","1540","5760"],["11","6888","3282","5775","1536"],["12","12663","3282","1925","4608"],["13","6888","4818","4200","2112"],["14","11088","4818","1575","5632"],["15","768","6930","1920","4620"],["16","2688","6930","6720","1320"],["17","9408","6930","1680","5280"],["18","12663","7890","3465","2560"],["19","2688","8250","2688","3300"],["20","5376","8250","1792","4950"],["21","7168","8250","2240","3960"],["22","11088","10450","5040","1760"],["23","0","11550","5376","1650"],["24","7168","12210","8960","990"]].map(r=>r.map(BigInt));

const g=(a,b)=>b?g(b,a%b):a;
const f=(a,b)=>{let d=g(a,b);return [a/d,b/d];};
const comps=[];
for(let i=0;i<24;i++)for(let j=i;j<24;j++){let a=rows[j][4]*16128n,b=rows[i][3]*13200n;if(a>=b&&24n*a<=25n*b)comps.push([i+1,j+1,...f(a,b)]);}
const res=comps.map(([i,j,a,b])=>[i,j,a.toString()+"/"+b.toString(),null,null,null,null]);
let R=[1n,1n];const lt=([a,b],[c,d])=>a*d<b*c;
for(let n=24;n<=180;n++){
 for(let i=0;i<comps.length;i++){let k=comps[i].slice(2),z=res[i],idx=n%2?5:3;
  let l=lt(R,k),t=lt(k,R);
  if(!l&&!t)throw Error('collision!');
  if(n%2){if(t)z[idx]=n;else if(z[idx+1]===null)z[idx+1]=n;}
  else{if(l)z[idx]=n;else if(z[idx+1]===null)z[idx+1]=n;}
 }
 R=n%2===0?f(R[0]*BigInt(n+1),R[1]*BigInt(n)):f(R[0]*BigInt(n),R[1]*BigInt(n+1));
}
const expected=[[1,3,"441/440",26,28,179,null],[6,16,"56/55",178,180,179,null],[8,11,"3072/3025",92,94,179,null],[14,16,"128/125",180,null,173,175]];
if(JSON.stringify(res)!==JSON.stringify(expected))throw Error(JSON.stringify(res));
~~~
