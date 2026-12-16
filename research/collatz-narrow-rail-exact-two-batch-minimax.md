# Exact two-batch minimax on the consecutive threshold rails

The [leading two-batch result](https://github.com/eliottcassidy2000/math/blob/feca12fbe1ad643e60cfb466c911104589f61fed/research/collatz-narrow-rail-two-batch-constant-one-lie.md) shows cost 2 sqrt(5N)+O(1) for N sorted boards with alternating break classes. The exact cost is now computable without enumerating first-stage transcripts. **In two batches, class and full board location have exactly the same optimal cost for every N**, unlike the [full-feedback setting](https://github.com/eliottcassidy2000/math/blob/eeae43a5b1489cb0b16d57149970b6c7e4d03358/research/collatz-consecutive-rails-exact-threshold-budgets-class-versus-board.md).

For 16 scales (N=32) the cost is **23**: split into eight consecutive four-board blocks and read each separator twice (14 reads). An honest first block needs 9 reads. For 21 scales the cost is **27**, and for 1024 scales **200**. The last has a strategy with 101 first reads, all single-copy cuts, and 99 second reads. The literal claim uses the existing [three-copy factor construction](https://github.com/eliottcassidy2000/math/blob/a88d9ecb09a0c2cead343ed3e7c781680164279a/research/collatz-optimal-threshold-strategy-three-copy-compilation.md).

## Exact second-stage bound for a given first bank

Let the nonempty first-stage blocks have length x_i+1. A separator is light if read once, heavy if read twice or more. At the honest transcript for block i, the exact second-stage cost is
```
C_i = 3 x_i + sum over adjacent blocks j across a light separator of (x_j+2).
```
All internal cuts in i distinguish adjacent opposite classes and must be read three times, since either board has a lie remaining. Within an adjacent light block, both such boards already used their lie, so each cut needs one. The separator joining i to such a block needs two more reads, since its adjacent boards have remaining lie budgets 1 and 0. These demands involve disjoint cuts. The same reads suffice to locate the whole board: every two remaining candidates are separated by enough copies in their interval for their sum of remaining lie budgets.

A nonhonest transcript has only zero-lie possibilities, at most two blocks. Their first truthful words must be at distance exactly two if two distinct blocks are possible: distance at most two by the triangle inequality, and even by Hamming parity. If adjacent across a twice-read separator, second-stage location costs x_i+x_j+1. This is bounded by max(3x_i,3x_j,1). If separated by two light cuts, the middle block's honest cost pays both x_i and x_j and more than the one boundary read needed. A single surviving block just costs x_i. Three distinct possible blocks would have to have first words at pairwise distance two on a strictly ordered Hamming chain, which is impossible because distances add along the chain. Thus with a positive second-stage capacity C all nonhonest transcripts fit whenever all C_i≤C. Triple first reads can then be reduced to double without increasing the budget. At C=0, all cuts must be triple first reads, giving 3(N−1).

## Compress all first banks to a chain knapsack

Cut the block line at every heavy separator. A chain of j light-linked blocks costs j+1 units in the first-batch accounting, with a global refund of 2: internal light separators cost j−1 and heavy seams between chains cost two. For second capacity C the chain's maximum number of boards is
```
j + max sum x_i,
subject to x_i nonnegative integers and
3x_i + sum_{j adjacent in the chain}(x_j+2) ≤ C.
```
Compute the maximum by carrying only the last two x coordinates. Every size between j and the chain maximum is attained by decreasing coordinates. A knapsack over chain weights j+1 gives the maximum boards served by each first-stage cost. Use weights only up to the best known total budget plus 2. In the replay without a cap at N+1, a second knapsack coordinate records the number of blocks, which cannot exceed N. Alternatively, the cap at N+1 is valid for the displayed large cases: the explicit balanced-block bound is at most N for N≥20 (take K=5 if N is 20 through 24, and K=6 thereafter), so first-stage weights above N+1 cannot improve it for C≥1. For N=2 through 10 the transcript replay supplies a direct check. All implemented cuts fit three physical copies.

## Exact replay (JavaScript)

```js
function direct(N){
 let best=3*(N-1),W;
 for(let K=1;K<=N;K++)best=Math.min(best,K+5*Math.ceil(N/K)-2);
 for(let C=1;C<best;C++){
  let X=Math.floor(C/3), A=Math.min(N+1,best-C+2),dim=X+1, q=new Int32Array(dim*dim),h=new Int32Array(dim*dim),pref=new Int32Array(dim);
  q.fill(-100000);for(let x=0;x<=X;x++)q[x]=x;
  const cap=[];
  for(let l=1;l<A;l++){
   let M=-1;for(let p=0;p<=X;p++)for(let x=0;x<=X;x++)if(p+3*x+(l===1?0:2)<=C) M=Math.max(M,q[p*dim+x]);
   cap[l+1]=M<0?-Infinity:l+M;
   h.fill(-100000);
   for(let x=0;x<=X;x++){
     let v=-100000;
     for(let p=0;p<=X;p++){v=Math.max(v,q[p*dim+x]);pref[p]=v;}
     for(let y=0;y<=X;y++){
       const b=Math.min(X,C-3*x-y-(l===1?2:4));
       if(b>=0 && pref[b]>=0)h[x*dim+y]=pref[b]+y;
     }
   }
   [q,h]=[h,q];
  }
  let dp=Array(A+1).fill(-Infinity),prev=[];dp[0]=0;
  for(let i=2;i<=A;i++){
   for(let w=2;w<=i;w++)if(dp[i-w]+cap[w]>dp[i]){dp[i]=dp[i-w]+cap[w];prev[i]=w;}
   if(dp[i]>=N){let a=i-2+C;if(a<best){best=a;let chains=[];for(let j=i;j>0;j-=prev[j])chains.push(prev[j]-1);W={C,b:i-2,chains,cap:dp[i]};}break;}
  }
 }
 return {N,best,W};
}

function brute(N){
 let best=3*(N-1), m=Array(N-1);
 function test(b){
   let obs=new Map;
   for(let i=0;i<N;i++){
     let bits=m.map((x,j)=>i<=j?x:0);
     function add(t,d){let k=t.join(),A=obs.get(k)??[];A.push([i,d]);obs.set(k,A);}
     add(bits,0);
     for(let j=0;j<m.length;j++)if(m[j]){
       let t=bits.slice();t[j]+=i<=j?-1:1;add(t,1);
     }
   }
   let C=0;
   for(let A of obs.values()){
     let need=[];
     for(let x=0;x<A.length;x++)for(let y=x+1;y<A.length;y++)if((A[x][0]+A[y][0])%2)
       need.push([A[x][0],A[y][0]-1,3-A[x][1]-A[y][1]]);
     need.sort((u,v)=>u[1]-v[1]);
     let a=Array(N-1).fill(0),used=0;
     for(let [l,r,k] of need){
       for(let j=l;j<=r;j++)k-=a[j];
       for(let j=r;j>=l&&k>0;j--){let g=Math.min(k,3-m[j]-a[j]);a[j]+=g;used+=g;k-=g;}
       if(k>0)throw Error("supply");
     }
     C=Math.max(C,used);if(b+C>=best)return;
   }
   best=b+C;
 }
 function go(i,b){if(b>=best)return;if(i===m.length){test(b);return;}for(let d=0;d<4;d++){m[i]=d;go(i+1,b+d);}}
 go(0,0);return best;
}

const want=[3,5,5,7,7,9,9,10,11];
for(let n=2;n<=10;n++)if(brute(n)!==want[n-2]||direct(n).best!==want[n-2])throw Error("small cross-check");
for(const [n,b] of [[32,23],[42,27],[64,34],[128,49],[256,69],[512,99],[1024,141],[2048,200]]){
 const r=direct(n);if(r.best!==b)throw Error("large replay");console.log(r);
}
```

This prices a fixed physical comparison model on selected Collatz rails. It does not prove descent or construct a shared tetrahedral edge in a narrow crop.
