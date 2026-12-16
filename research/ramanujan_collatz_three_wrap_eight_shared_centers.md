# Eight shared centers suffice for the full three-wrap raw-order bank

The [first-strip lift](https://github.com/eliottcassidy2000/math/blob/217e8033aea11ed5d22d9e97bcef46ba7dbce7fd/research/weil-collatz-first-strip-shared-centers-seventeen-factors.md) uses 17 independent prime divisibility conditions and a common square of radius O(M^(16/17)). If products are allowed to use all three wraps at the **same** cap P<4M, only **eight** prime conditions are necessary, and the common radius drops to **O(M^(7/8))** for infinitely many roots on each original signed merger progression. The hidden table can be either member of any of the ten pairs and one wrong report is correctable. This is not square-root radius or a minimum for arbitrary factorizations.

For scale i, write the smaller table m_i=(a_i M+d_i)/b_i. At wrap j choose the product
[
 P=j m_i+s=(ja_i/b_i)(M+C),\qquad 0\le s<12j,\qquad C=(j d_i+b_i s)/(j a_i).
]
It has opposite residue parities on the two tables at that scale, for large M. Only j≤3 and P<4M are allowed. Group all these products by rational center C. A center can supply *several distinct physical cells to the same scale*: at C=8 on the plus rail the root supplies M+8, 2(M+8), 3(M+8). The first-wrap count discards this multiplicity. On the reflected rail use C=4 at the root instead. Equal products shared across different scales are read only once. For any one scale, the three covering products are distinct.

The exact count within the common-growing-prime construction is eight centers on each rail. There are 16 or 19 centers shared between different scales. Enumerate a subset of those, and for each remaining deficit choose the largest available single-scale multiplicities until it is filled. This is optimal for each subset since choices at different remaining scales are independent. The eight-center witnesses, in order, are 8/1, 190/21, 241/26, 83/9, 343/36, 139/16, 153/26, 731/112 and 4/1, 62/21, 71/26, 25/9, 89/36, 53/16, 27/26, 129/112. The lower bound is on the number of centers used to give every scale at least three parity-separating products. A parity-only decoder correcting one wrong bit requires that coverage even with feedback, since two tables can agree on a noisy transcript if the entire accessible bank disagrees in at most two positions. The bound does not address factorizations outside this prime-sharing design.

Assign one distinct new prime of size comparable to T to each center, avoiding the fixed denominators and slope numerators. Divisibility of the products at that center becomes one linear congruence on M; distinct centers cannot share a growing prime since its divisibility would extend to a fixed nonzero center difference. CRT along the common integral merger progression admits a root M comparable to T^8. The factors q and P/q have size O(M^(7/8)) uniformly for all chosen products. Under the modulus-comparable-root convention this balanced exponent is best for eight prime conditions: some prime is O(M^(1/8)), forcing its other factor to be Omega(M^(7/8)). This does not constrain a CRT root unusually small relative to the combined modulus.

To separate different scales, retain the broad first-wrap gap cells: for each scale other than the largest, pick three distinct diagonal squares just above both orders of that scale, below twice its order, and below the next scale. This uses O(sqrt(M)) radius and only the first wrap. Every pair of tables from different scales differs at three such cells (use the smaller scale's gap), and the center products separate all same-scale pairs at distance at least three. Choose open slope subintervals away from the finitely many selected strip slopes so no cell collides.

```js
const T=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]], wanted=[["8/1","190/21","241/26","83/9","343/36","139/16","153/26","731/112"],["4/1","62/21","71/26","25/9","89/36","53/16","27/26","129/112"]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let rail=0;rail<2;rail++){
 const groups=new Map();
 for(let i=0;i<10;i++){
  const [a,b,d0]=T[i],d=rail?12*(a-b)-d0:d0;
  for(let j=1;j<=3;j++)if(j*a<=4*b)
   for(let s=0;s<12*j;s++){
    const n=j*d+b*s,q=j*a,g=gcd(n,q);
    if(j*a===4*b&&n>=0)continue;
    const key=[n/g,q/g].join('/');
    const row=groups.get(key)??Array(10).fill(0); row[i]++;groups.set(key,row);
   }
 }
 const cross=[...groups.values()].filter(r=>r.filter(Boolean).length>1);
 if(cross.length!==[16,19][rail])throw Error('cross-center count');
 const self=Array.from({length:10},(_,i)=>
  [...groups.values()].filter(r=>r[i]&&r.filter(Boolean).length===1)
   .map(r=>r[i]).sort((a,b)=>b-a));
 let min=30;
 for(let s=0;s<(1<<cross.length);s++){
  let t=0,hit=Array(10).fill(0);
  for(let j=0;j<cross.length;j++)if(s>>j&1){
   t++;for(let i=0;i<10;i++)hit[i]+=cross[j][i];
  }
  for(let i=0;i<10;i++){
   for(let j=0;hit[i]<3&&j<self[i].length;j++) {t++;hit[i]+=self[i][j];}
   if(hit[i]<3)t=30;
  }
  min=Math.min(min,t);
 }
 if(min!==8||new Set(wanted[rail]).size!==8)throw Error('center budget');
 if(Array.from({length:10},(_,i)=>i).some(i=>
  wanted[rail].reduce((s,k)=>s+groups.get(k)[i],0)<3))throw Error('coverage');
}

```
