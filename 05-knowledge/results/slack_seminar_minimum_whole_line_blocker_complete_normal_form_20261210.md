# Complete normal form of the 22-site whole-line blockers

The three-line upper bound has no other minimum whole-line geometry: **every** 22-site blocker that is a union of full $\mathbb F_8$-lines consists of three concurrent lines. After translating their common point to zero, its directions are precisely the 98 triples of the [two handed normal forms](slack_seminar_punctured_ray_chiral_normal_form_20261210.md). Consequently there are $512\cdot98=50,176$ such embedded whole-line blockers. This is not a classification of all 22-site blockers.

First, a minimum whole-line design needs exactly three distinct lines ([size bound](slack_seminar_three_line_plane_box_blocker_optimal_20261210.md)). No line can be constant on a coordinate: choose a plane on that coordinate that avoids all constants on any lines constant there. Such a plane exists because up to three labels fit in the other affine plane. At most eight sites remain, four on each of the other lines. To block the two other axes, that must project to an eight-site two-axis optimum. By Euler's equality result it is a permutation graph sending planes to nonplanes. If one of the two surviving lines is constant on either other axis, four sites already repeat a coordinate. Otherwise its four sites project to a plane on each axis, also impossible. This rules out all degenerate directions without a search.

If three lines at size 22 are not concurrent, their intersection graph must be a path, with two distinct intersections on a central line (the third pair is disjoint). Translate the first intersection to zero and change coordinate scales to send the second to $(1,1,1)$. Then the central line is the diagonal; one spoke passes through zero, and the other through $(1,1,1)$. The replay checks all 48 possibilities for each noncentral direction, allowing equal spoke directions, and rules out every such two-center chart. For the remaining concurrent chart, the same replay enumerates the $\binom{49}{3}$ triples of nondegenerate directions and counts exactly 98 covers. The two handed scaling classes already account for all 98. Distinct full three-line blockers are determined by their lines: a different line could meet their union at at most three points, not eight.

```js
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&8)a^=11;}return z;}
const P=[];
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++){let d=a^b^c;if(d>c)P.push([a,b,c,d]);}
const boxes=Array(512).fill(0n);let j=0;
for(const X of P)for(const Y of P)for(const Z of P){
  for(const x of X)for(const y of Y)for(const z of Z)boxes[64*x+8*y+z]|=1n<<BigInt(j);
  j++;
}
const full=(1n<<BigInt(j))-1n;
function line(a,b,h) {
  let m=0n;
  for(let x=0;x<8;x++)m|=boxes[64*(x^h)+8*(mul(a,x)^h)+(mul(b,x)^h)];
  return m;
}
const charts=[],off=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++){charts.push(line(a,b,0));if(a!==1||b!==1)off.push([line(a,b,0),line(a,b,1)]);}
let paths=0, through=0;
const diag=line(1,1,0);
for(const [a] of off)for(const [,b] of off)if((diag|a|b)===full)paths++;
for(let a=0;a<49;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++)if((charts[a]|charts[b]|charts[c])===full)through++;
if(paths!==0||through!==98)throw Error("incorrect census");
console.log({paths,through,embedded:512*through});
```
