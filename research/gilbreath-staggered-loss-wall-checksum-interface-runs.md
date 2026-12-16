# Staggered interval losses: one pooled wall checksum modulo 4, exact interface runs modulo 8

This answers the [staggered-interval question](https://app.slack.com/archives/C0CR5PHT4LR/p1797386119369309). The absolute-difference model is the one in [Chase et al.](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf). The construction below applies to any starting row odd only at its left endpoint, including the first row of prime differences. It is a readout identity, not a proof of Gilbreath.

Let a(r,j) be the row-r entry at j, with r=0 designating the initial odd-wall row. Let δ(r,j)=2 min(a(r,j),a(r,j+1)). An endpoint-corrected interval loss on cells [i,k] is exactly the sum of δ on edges i through k−1:
```
2 sum(a_i,...,a_k) − sum(|a_(j+1)−a_j|, i≤j<k) − a_i − a_k.
```
The recursion is adjacent *addition* minus δ. Iterating gives
```
a(t,0) = sum_j C(t,j) a(0,j)
           − sum_(0≤r<t) sum_(0≤j≤t−1−r) C(t−1−r,j) δ(r,j).
```
All equalities here are on integers before reduction.

## Modulo 4: arbitrary right endpoints

Only j=0 is ever an odd/even edge. Every interior δ vanishes modulo 4. The wall term has Pascal coefficient 1 at every depth. Thus take any interval starting at the wall in each row, with any positive right endpoint, and sum the endpoint-corrected losses modulo 4. Subtract that single pooled checksum from the Pascal seed term modulo 4. The checksum is twice the parity of the number of rows in which the odd wall entry is less than its even neighbor. More generally, arbitrary staggered intervals in each row give the same result if they cover the wall edge with odd multiplicity there. Pooling does not require knowing the individual comparisons. It gives the wall residue, not the wall height.

## Modulo 8: compress to the marked interfaces first

Supply each wall-edge loss modulo 8 separately (or as a supplied pooled sum across rows). On an interior edge, write a(r,j)=2b(r,j), so δ=4 min(b_j,b_(j+1)). The parities of b are given by the one-sided Rule 90/Pascal evolution of the original half-gaps; no comparison signs are needed to generate those parities. On edges where both parities are zero the loss is zero mod 8; where both are one the loss is four mod 8. Only opposite-parity edges have an unknown loss bit. Delete all other edges from the query vector after correcting their known contributions.

In a row r the target on the remaining ordered edge list is the binary vector C(t−1−r,j) mod 2 restricted to those interfaces. Every physical interval reads an interval of the compressed edge list after known corrections; every such compressed interval can be implemented. The exact number of reads in that row is the **number of runs of ones** in the restricted vector, in the model where the interface bits are arbitrary and the oracle reads interval XORs. The run decomposition attains it. For the lower bound, pad the target with zeros and difference it; every query contributes at most two nonzero boundaries, and the target has two per run. Adaptivity cannot improve worst case on the unrestricted bits: on the all-zero transcript the queried vectors must span the target, or a kernel input has the same transcript and opposite output. This lower bound is about the read interface, not a claim that arbitrary signs occur on prime windows.

For example, at t=127 the initial interior target selects the even j in 1,…,126. If all 126 edges are interfaces, it needs exactly 63 interval reads in that row. If only the even j are interfaces, the same target needs just one. The mechanism is restriction to named interfaces before pooling, not a change to the Pascal row. In particular the two cases do not assert that either interface pattern occurs at this depth in the actual prime array.

## Replay

Checks exact reconstruction on 4,096 deterministic odd-wall boards with staggered right endpoints; also exhausts the minimum XOR-interval count for all 1,022 nonempty-width masks of widths one through nine.
```js
let seed=1729;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>24;};
const mod=(x,m)=>((x%m)+m)%m;
const parityMask=(n,j)=>(j&n)===j;
const loss=(row,i,j)=>{
 let x=row[i]+row[j];
 for(let k=i+1;k<j;k++)x+=2*row[k];
 for(let k=i;k<j;k++)x-=Math.abs(row[k+1]-row[k]);
 return x;
};
for(let z=0;z<4096;z++){
 const len=3+rnd()%45,t=1+rnd()%(len-1);
 const a=Array.from({length:len},(_,i)=>2*rnd()+(i===0?1:0));
 let bin=[1];for(let r=0;r<t;r++){const q=Array(bin.length+1).fill(0);bin.forEach((v,j)=>{q[j]=(q[j]+v)%8;q[j+1]=(q[j+1]+v)%8;});bin=q;}
 const base=mod(bin.reduce((v,b,j)=>v+b*a[j],0),8);
 let rows=[a];
 for(let r=0;r<t;r++)rows.push(rows[r].slice(1).map((v,j)=>Math.abs(v-rows[r][j])));
 let w4=base,w8=base;
 for(let r=0;r<t;r++){
  const n=t-1-r,row=rows[r],half=j=>(row[j]>>1)&1;
  w4-=loss(row,0,1+rnd()%(row.length-1));
  w8-=loss(row,0,1);
  const marked=[];
  for(let j=1;j<=n;j++){
   if(half(j)!==half(j+1))marked.push(j);
   else if(half(j)&&parityMask(n,j))w8-=4;
  }
  for(let k=0;k<marked.length;k++){
   if(!parityMask(n,marked[k]))continue;
   const i=marked[k];
   while(k+1<marked.length&&parityMask(n,marked[k+1]))k++;
   const j=marked[k];
   w8-=loss(row,i,j+1);
   for(let m=i;m<=j;m++)if(half(m)&&half(m+1))w8+=4;
  }
 }
 if(mod(w4,4)!==rows[t][0]%4||mod(w8,8)!==rows[t][0]%8)throw Error('row '+z);
}
let masks=0;
for(let n=1;n<=9;n++){
 const intervals=[];
 for(let i=0;i<n;i++)for(let j=i;j<n;j++)intervals.push(((1<<(j-i+1))-1)<<i);
 const dist=Array(1<<n).fill(-1), queue=[0];dist[0]=0;
 for(let k=0;k<queue.length;k++)for(const v of intervals){let y=queue[k]^v;if(dist[y]<0){dist[y]=dist[queue[k]]+1;queue.push(y);}}
 for(let p=0;p<(1<<n);p++){let starts=p&~(p<<1),r=0;while(starts){r++;starts&=starts-1;}if(r!==dist[p])throw Error("mask "+p);masks++;}
}
if(masks!==1022)throw Error('count');
```
