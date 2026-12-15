# The depth-eight zero exception reduces to 220 compositions

The [depth 8–9 census](https://github.com/eliottcassidy2000/math/blob/7dfd7ba2f78dc8c7cbdce7222f62ec495101eccb/research/gilbreath_depth8_9_first_modsix_exact_zero_split.md) finds one chart where a six-divisible normalized apex appears before the first exact zero. Here is a compact independent check of that chart only. For the mod-three chart 2212211211 the least positive half-gaps are (3,1,2,3,1,3,2,1,3). Add 3 times a nonnegative integer to each slot. Up through half-span 28, these lifts are exactly the weak compositions of 0,1,2,3 into nine parts, a total of 220. The table counts nonzero mod-5/mod-7 wheel compatibility by requiring the prefix offsets *not* to fill the relevant residue set.

| Half-span | Candidates | Pass 5 | Pass 5 and 7 | Apex counts among both-wheel survivors |
|---:|---:|---:|---:|---|
| 19 | 1 | 1 | 0 | none |
| 22 | 9 | 0 | 0 | none |
| 25 | 45 | 10 | 8 | 1: four; 3: two; 6: two |
| 28 | 165 | 50 | 44 | 0: 36; 2: four; 6: two; 9: two |

There are ten labels, so larger primes cannot prohibit every translation. The two parity rails are the first and last gaps: the odd positions of the eighth Pascal row are precisely 0 and 8. The min-span split nevertheless cannot be read from parity alone: both height six candidates at 25 have even endpoint parity, and no compatible zero occurs at that span. The consecutive primes 783743 through 783799 realize zero at the next compatible half-span.

~~~js
const r=[3,1,2,3,1,3,2,1,3];
const E=["1;1;0;{}","9;0;0;{}","45;10;8;{\"1\":4,\"3\":2,\"6\":2}","165;50;44;{\"0\":36,\"2\":4,\"6\":2,\"9\":2}"];
for(let t=0;t<=3;t++){
 let n=0,a=0,b=0;const H={};
 function go(k,left,G){
  if(k<8){for(let d=0;d<=left;d++)go(k+1,left-d,G.concat(r[k]+3*d));return;}
  let x=G.concat(r[k]+3*left),s=[0];for(const q of x)s.push(s.at(-1)+2*q);n++;
  if(new Set(s.map(v=>v%5)).size===5)return;a++;
  if(new Set(s.map(v=>v%7)).size===7)return;b++;
  while(x.length>1)x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));
  H[x[0]]=(H[x[0]]||0)+1;
 }
 go(0,t,[]);
 const v=[n,a,b,JSON.stringify(H)].join(";");if(v!==E[t])throw Error(v);
 console.log(19+3*t,v);
}
~~~
