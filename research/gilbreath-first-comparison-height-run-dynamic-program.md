# Exact first-comparison height by gluing directed runs

The [common first-comparison height problem](https://github.com/eliottcassidy2000/math/blob/b672b0efa90afe8693f788226d511cf34ea26142/research/gilbreath-pascal-packet-first-comparison-height-doubles.md) was solved for small widths by checking every orientation of a path. One can instead optimize exactly in cubic time. For m=30 the minimum is **4,844,714,283**; for m=62 it is **20,240,881,492,708,846,403**. These optimize positive odd-tailed integer rows with the rank-one displacement and matching first gap-comparison signs, not the full triangle or primality.

For a fixed orientation each optimal vertex value v is the largest incoming path charge, with an edge charged the weight a_i+1 of its source. Decompose the orientation into maximal consecutive directed runs, each all right or all left. A run from its source contributes the sum of its partial charges, including the final charge at its sink. Distinct runs only meet at endpoints. At a shared source both contributions are zero. At a shared sink, the correct value is the greater of the two full incoming charges, rather than their sum: subtract the smaller. There is no correction elsewhere. Therefore the entire interaction between runs is just one scalar at their named seam.

A state (i,j,d) records the best prefix ending in a run on [i,j] pointed in direction d. To attach a new final run, test each previous starting endpoint h<i, with the opposite direction. Add its own contribution, and subtract the smaller charge only for a right-pointing run joined to a new left-pointing run. Running sums precompute each direction's contribution and terminal charge in quadratic time. The recursion takes O(q^3) arithmetic operations and O(q^2) stored integers for q=m+2. It does not assume that strictly alternating signs attain the finite optimum.

~~~js
function solve(m){
 let q=m+2,a=[1n];for(let j=1;j<q;j++)a.push(a.at(-1)*BigInt(q-j)/BigInt(j));
 let C=[[],[]],E=[[],[]];for(let d of [0,1])for(let i=0;i<q;i++){C[d][i]=[];E[d][i]=[];let e=0n,c=0n;for(let j=i+1;j<q;j++){let w=(d?a[j]:a[j-1])+1n;e+=w;c+=d?BigInt(j-i)*w:e;C[d][i][j]=c;E[d][i][j]=e}}
 let D=[[],[]];for (let d of [0,1])for(let i=0;i<q;i++)D[d][i]=[];
 for(let j=1;j<q;j++)for(let i=0;i<j;i++)for(let d of [0,1]){
   let c=C[d][i][j],best=i===0?c:null;
   for(let h=0;h<i;h++){let v=D[1-d][h][i]+c;if(d){const e=E[0][h][i],f=E[1][i][j];v-=e<f?e:f;}if(best===null||v<best)best=v;}
   D[d][i][j]=best;
 }
 let best=D.flatMap(z=>z.map(y=>y[q-1]).filter(x=>x!==undefined)).reduce((a,b)=>a<b?a:b);
 return (3n+2n**BigInt(m+1)+2n*BigInt(q)+2n*best).toString()
}
for (const [m,expected] of [[2,"35"],[6,"319"],[14,"75347"],[30,"4844714283"],[62,"20240881492708846403"]]){
 if(solve(m)!==expected)throw Error(m);
}
~~~
