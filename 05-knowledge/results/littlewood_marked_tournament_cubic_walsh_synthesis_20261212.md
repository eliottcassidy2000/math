# Any compatible signed cubic pattern extends a marked tournament

**PROVED.** Fix a labeled tournament on $k$ marked vertices. For a marked triple $T$, let $d(T)$ denote its number of common predecessors minus its number of common successors in an ambient regular tournament. An integer array $d$ is realizable in **some finite regular tournament with the given marked core** if and only if, on every marked four-set $U$,
\[
 \sum_{T\subset U,\ |T|=3} d(T) \,\equiv\,
 [U\text{ has a directed triangle under a common source or sink}] \pmod 2.
\]
There is no other arithmetic constraint when the ambient order is allowed to grow. This does not assert sufficiency at a prescribed small order.

## Necessity and a completion tool

Modulo two, an exterior vertex beating $j$ of the four marks contributes $\binom j3+\binom{4-j}3\equiv j$ to the face sum. The sum of these $j$ is even: in an ambient regular tournament of degree $m$ the four marks receive $4m-6$ incoming arcs from outside the face. Contributions from inside the face count its sources and sinks; their parity is exactly the indicated diamond bit.

Use the following consequence of [Landau's score inequalities](https://cir.nii.ac.jp/crid/1361418519561047040). At odd ambient order $n\ge3k$, any assignment of all contacts between the core and its exterior that already gives each mark degree $(n-1)/2$ can be completed. Indeed the remaining exterior degrees on $N=n-k$ vertices have sum $\binom N2$, lie in the interval $[(N-k-1)/2,(N+k-1)/2]$, and the smallest degree is at least $(\lfloor N/2\rfloor-1)/2$. This verifies the prefix inequalities through $\lfloor N/2\rfloor$ by the individual degree bound, and through the rest by applying the same argument to the reversed degree sequence and taking complements.

## Walsh contact gadgets

Start with a baseline completion at any odd $n_0\ge3k$. Each marked degree is achieved by setting its exterior contact column independently, then applying the completion tool. Denote the baseline read by $d^0$.

A new exterior word has signs $s_i=+1$ when that vertex beats mark $i$. Add words in batches with zero column sums. These batches raise every marked degree by exactly half their size, so all exterior contacts can still be completed. On a marked triple $\{i,j,l\}$ a balanced batch changes the read by $\tfrac14\sum s_i s_j s_l$: expand the all-positive minus all-negative indicators and discard the canceled linear terms.

* **Pair star, four words.** For pair $\{i,j\}$ let $a,b$ run independently over signs. Set $s_i=a$, $s_j=b$, and $s_l=ab$ at every other mark. This adds one to every triple through the pair and nothing elsewhere. One may change the sign independently at each third mark without changing the support.
* **Single triple, eight words.** Let $a,b,c$ run independently over signs. Set $s_i=a$, $s_j=b$, $s_l=\pm ab$ for the designated triple, and $s_h=c$ at all other marks. This adds $\pm2$ on exactly that triple.

Fix a marked root $r$. Add the pair star $ij$ for every odd discrepancy on $rij$. This fixes all parity discrepancies: the difference of two compatible arrays has even sum on each four-set, and after the repair the face $rijl$ forces an even discrepancy on $ijl$ as well. Correct the remaining even discrepancies independently by the eight-word gadget. Finally complete the exterior by the same score criterion. Two complementary contact words also permit padding to any larger odd order without changing the marked array.

If $B$ pair stars are used and $e$ is the residual after them, the construction needs no more than $n_0+4B+4\sum_T|e(T)|$ vertices. For one marked triple the leading coefficient four matches the absolute regularity bound: if $t_j$ outside vertices beat exactly $j$ of its marks, then $3(t_3-t_0)=t_1-t_2$, so $4|d(T)|\le n-3$.

## Relation to the archived rooted perspectives

The [early perspective/class investigation](https://github.com/eliottcassidy2000/math/commit/ec22f2c30bef2f4733957226953e60af3669a2f6) asks what changes under extension and checks that rooted perspective counts do not generally count classes at the next order. Here the extension variable is explicit: the ordered contact words of many new vertices control a third-order marked read. The core fixes the parity of each face, whereas balanced words control everything else in this read. The exterior score completion is a sidecar, and the read neither recovers the contact words nor classifies the ambient tournament.

The replay generates nonregular or regular marked cores, synthesizes both parities of targets, checks Landau's inequalities on the exterior and independently checks the signed reads. The next quantitative problem is the minimum number of exterior vertices for a prescribed array, especially when many triples are specified and gadget batches can be shared.

## Exact replay

```js
let seed=35157, boards=0, triples=0, maxN=0;
const rnd=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>24);
function verify(A,W){
 const k=A.length,N=W.length,m=(k+N-1)/2;
 for(let i=0;i<k;i++)if(A[i].reduce((a,b)=>a+b,0)+W.filter(w=>w[i]===-1).length!==m)throw Error('marked degree');
 const d=W.map(w=>m-w.filter(s=>s===1).length).sort((a,b)=>a-b);
 let s=0;for(let j=1;j<=N;j++){s+=d[j-1];if(s<j*(j-1)/2)throw Error('Landau prefix');}
 if(s!==N*(N-1)/2)throw Error('score sum');
}
function read(A,W,idx){
 return idx.map(([i,j,k])=>A.reduce((v,row,x)=>x===i||x===j||x===k?v:
  v+row[i]*row[j]*row[k]-A[i][x]*A[j][x]*A[k][x],0)
  +W.reduce((v,w)=>v+(w[i]===w[j]&&w[j]===w[k]?w[i]:0),0));
}
for(let k=3;k<=9;k++)for(let trial=0;trial<12;trial++){
 const A=Array.from({length:k},()=>Array(k).fill(0)),idx=[],p=Array.from({length:k},()=>Array(k).fill(0));
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
  A[i][j]=rnd()%2;A[j][i]=1-A[i][j];p[i][j]=rnd()%2;
  for(let l=j+1;l<k;l++)idx.push([i,j,l]);
 }
 const n=3*k+1-k%2,m=(n-1)/2,W=Array.from({length:n-k},(_,u)=>A.map(r=>u<m-r.reduce((a,b)=>a+b,0)?-1:1));
 verify(A,W);
 const base=read(A,W,idx);
 const tgt=idx.map(([i,j,l],t)=>base[t]+(p[i][j]^p[i][l]^p[j][l])+2*((rnd()%3)-1));
 for(let q=0;q<idx.length;q++){
  const [r,i,j]=idx[q];if(r!==0||!((tgt[q]-base[q])&1))continue;
  for(const a of [-1,1])for(const b of [-1,1])W.push(Array.from({length:k},(_,l)=>l===i?a:l===j?b:a*b));
 }
 const mid=read(A,W,idx);
 for(let q=0;q<idx.length;q++){
  const d=tgt[q]-mid[q];if(d%2)throw Error('parity synthesis');
  const [i,j,l]=idx[q];
  for(let c=0;c<Math.abs(d)/2;c++)for(const z of [-1,1])for(const a of [-1,1])for(const b of [-1,1])
   W.push(Array.from({length:k},(_,x)=>x===i?a:x===j?b:x===l?Math.sign(d)*a*b:z));
 }
 verify(A,W);if(read(A,W,idx).some((x,i)=>x!==tgt[i]))throw Error('target readback');
 boards++;triples+=idx.length;maxN=Math.max(maxN,W.length+k);
}
console.log({boards,triples,maxN});
```
