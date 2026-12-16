# The third 30-wrap pentagon split needs exactly five fixed raw reads

The [two direct-vote splits](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md) need three reads for one fault. For the remaining pentagon {0,1,3,4,9} versus its complement, [the earlier eight-cell construction](https://github.com/eliottcassidy2000/math/blob/ca14abc1ab3d38a2699bb80cd5cc447bb6c4db92/research/ramanujan_collatz_petersen_thirty_wrap_raw_class_decoder.md) admits a sharper result: **five is the exact fixed budget for one wrong report**, on either rail for all sufficiently large roots of this 30-wrap placement. It does not test lower versus higher order or realize all fifteen Petersen edges

Index the 20 possible hidden orders by 2i (lower) and 2i+1 (upper). The class mask is 787407. Removing publicly known product parity turns each report into floor-quotient parity. Complementing an entire query word leaves distances unchanged. Its failure set is the collection of opposite-class pairs it does not separate. Four queries correcting one error would have pairwise disjoint failure sets. There is no empty failure set, so repeating a profile cannot help in four. The exact sweep includes even real products that may not admit square factors. Both rails give 374 normalized patterns, and the pairwise-disjoint graph has five triangles and no four-clique.

For five queries use the midpoints of the four open slope windows (242,252), (297,312), (6688,6720), (7128,7176), divided by 242. They yield normalized words 1048572, 1047612, 787404, 262128. The third is used twice. For slope θ choose each diagonal cell (n,n) with n=floor(sqrt(θM)), and also (n+1,n+1) in the third window. The normalized products approach the interior midpoints, so for large M all five distinct cells are within floor(sqrt(31M−1)) and give those words simultaneously. The minimum opposite-class distance is at least three. Identical *profiles* are not rereads of a physical cell.

Write order i as (a_i M+d_i)/b_i, with +12 for the alternate order. Reflect by d_i↦12(a_i−b_i)−d_i. The root progressions are M≡297+1536·145 and its negative minus 12, respectively, modulo 1536·242. Each floor event is at (qM+h)/242. Distinct integer slopes differ by at least one and |h|≤1100·242, so lexicographic sorting is exact for M>532400. At ties all bits toggle before reading the new half-open interval. The proof includes all micro-intervals at strip boundaries.

```js
const T=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]], L=242, all=(1<<20)-1,H=787407;
const P=[];for(let i=0;i<20;i++)if(H>>i&1)
 for(let j=0;j<20;j++)if(!(H>>j&1))P.push([i,j]);
const miss=m=>P.reduce((s,[i,j],k)=>s|((((m>>i)^(m>>j))&1)?0n:1n<<BigInt(k)),0n);
const norm=m=>m&1?m^all:m;
for(const rail of [1,-1]){
  const cut=[[0,0,0],[31*L,0,0]];
  for(let i=0;i<10;i++){
    const [a,b,d0]=T[i],d=rail===1?d0:12*(a-b)-d0;
    for(let e=0;e<2;e++)for(let j=1;j<=30;j++){
      const q=j*a*(L/b),h=j*(d+12*e*b)*(L/b);
      if(Math.abs(h)>1100*L)throw Error('offset range');
      if(q<31*L||(q===31*L&&h<0))cut.push([q,h,1<<(2*i+e)]);
    }
  }
  cut.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const S=new Set(); let word=0;
  for(let i=0;i<cut.length;){
    const [q,h]=cut[i];
    do{word^=cut[i++][2];}
    while(i<cut.length&&cut[i][0]===q&&cut[i][1]===h);
    if(i<cut.length)S.add(norm(word));
  }
  if(S.size!==374)throw Error('pattern count '+S.size);
  const Z=[...S].map(miss);
  if(Z.includes(0n))throw Error('perfect separator');
  let triples=0;
  for(let i=0;i<Z.length;i++)for(let j=i+1;j<Z.length;j++)if(!(Z[i]&Z[j]))
    for(let k=j+1;k<Z.length;k++)if(!(Z[k]&(Z[i]|Z[j]))){
      triples++;
      for(let w=k+1;w<Z.length;w++)if(!(Z[w]&(Z[i]|Z[j]|Z[k])))throw Error('four rows');
    }
  if(triples!==5)throw Error('triple count '+triples);
}
const bank=[1048572,1047612,787404,787404,262128];
for(const [i,j] of P)
  if(bank.reduce((s,m)=>s+(((m>>i)^(m>>j))&1),0)<3)throw Error('distance');
for(const [m,a,b] of [[1048572,242,252],[1047612,297,312],[787404,6688,6720],[262128,7128,7176]]){
  const r=norm(T.reduce((s,[u,v],i)=>s|((Math.floor((a+b)*v/(2*L*u))&1)*3<<(2*i)),0));
  if(r!==m)throw Error('midpoint');
}
```

## Sharp feedback budget: four

Since no one raw profile completely separates the classes, any possible first query has opposite-class inputs with the same true bit. On that common first reply both can still use their one lie. Two more queries cannot distinguish them: if their next true bits agree, take that answer and spend a lie if necessary on the last answer; if they differ, take the true bit of the first input and then the true last bit of the second. This always admits a shared transcript. Thus depth three is impossible.

The decision tree below uses the same four midpoint windows. A node is [normalized word, slope-window numerators, zero subtree, one subtree], with leaves class 0 and 1. The known baseline complement is determined by the publicly specified reference order m0, never by the hidden order. On repeat visits to one profile, pick the next diagonal square near its midpoint, not the earlier cell. A path uses at most four squares, so all lie in their windows for sufficiently large M. Replay all 20 boards with the lie on each possible queried position or no lie.

```js
const tree=[1047612,[297,312],[1048572,[242,252],1,[1047612,[297,312],1,[787404,[6688,6720],0,1]]],[787404,[6688,6720],[262128,[7128,7176],[262128,[7128,7176],1,0],0],[787404,[6688,6720],[787404,[6688,6720],0,1],1]]];
for(let h=0;h<20;h++)for(let fault=-1;fault<4;fault++){
  let t=tree,k=0;
  while(Array.isArray(t)){
    const [m,interval,z,o]=t;
    const a=(m>>h&1)^(k++===fault);
    t=a?o:z;
  }
  if(k>4||t!==(787407>>h&1))throw Error('decision tree');
}
```
