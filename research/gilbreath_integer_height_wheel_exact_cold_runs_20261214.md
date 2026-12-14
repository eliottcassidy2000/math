# Exact all-prime-wheel maxima for bounded unit-step gap runs

**FINITE-EXACT**, with an unconditional consequence for actual prime runs under the stated cap. This is not a cap-free bound, a result on the primes' higher integer difference rows, or a proof of Gilbreath.

Let h_i be positive half-gaps, 1 ≤ h_i ≤ H, with |h_(i+1)−h_i|=1. A run of L cold comparisons has L+1 half-gaps and L+2 labels. Its offset set is 0 plus the partial sums of 2h_i. Admissibility means missing at least one residue at every prime; the starting shift can be chosen independently in each prime wheel. The exact maxima:

| Full gap cap 2H | 3·5·7·11·13·17 wheel max | All-prime max L | DFS visits excluding L+1 |
|---:|---:|---:|---:|
|14|26|26|0|
|16|34|32|169|
|18|34|32|317|
|20|36|32|490|
|22|57|51|467|
|24|57|51|573|
|26|64|59|834|
|28|96|72|14158|
|30|96|72|15566|
|32|96|82|11769|

For example, at cap 16 the witness is
`1,2,3,4,3,2,1,2,3,4,5,4,5,4,3,2,3,4,5,6,7,6,5,4,5,6,7,8,7,8,7,8,7`.
The replay emits a witness at every cap. Rule 90 cannot provide this exclusion: the half-gap parities alternate for every candidate and the comparison row consists entirely of ones, so no choice of rise/fall survives its mod-2 projection. The odd wheel keeps both the integer height and the running prime phase.

## Exact exclusion by two certificates

Start with [Littlewood's cap-free sign-word wheel](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md). Replace its residue of the last gap by the integer h, so a state (r,h) keeps both r and r−2h in the units modulo 255255; an edge sends (r,h) to (r+2h′,h′), h′=h±1 within the cap, when the target is present. This is an integer-height strip over the residue transfer, not a new claim about the uncapped entropy. The older [graded Collatz transfer](https://github.com/eliottcassidy2000/math/blob/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6/01-canon/theorems/THM-4631-level-factorisation-of-the-compressed-twisted-transfer-operator-of-the-px-plus-1-maps-fast-modes-are-the-doubling-cycles-on-the-units-mod-p-i.md) suggests asking whether a bounded lift can still support a recurrent cycle. Here it cannot at these caps: topological removal exhausts the graph.

1. Compute the longest path from each state in reverse topological order. This upper bound on the number of remaining comparisons is exact for the first wheel. For target L discard any node whose height in the DAG is shorter than the remaining target.
2. As a surviving path extends, update independent occupancy masks of the **unshifted** offsets for every remaining prime p≤L+2. Start with the two labels, including the zero offset. If a mask becomes full, the entire extension is excluded and cannot return. Primes p>L+2 cannot be filled; parity is automatic. The first wheel and mask conditions together are exactly admissibility of that path's offset list (CRT allows independent choices of translations). Thus the search is exhaustive. The failed L+1 together with a witness at L is decisive, since any longer run has an admissible prefix of length L+1.

Unlike the [Pell double mountain](https://github.com/eliottcassidy2000/math/blob/39b750fd5e2e44d278c314f209317b31e11bbae0/research/gilbreath_pell_double_mountain_cold_delay_20261214.md), this lets heights turn at any interior point and tests the real residue image of each piece rather than extending each chart to a full signed square image. The [simplex/cuboid archive](https://github.com/eliottcassidy2000/math/blob/99b7f71cbce27f9cdc609ef428f40f0131ea387c/07-reflections/simplex-cuboid-duality.md) supplies the decomposition analogy: keep the marked seam between first-wheel path capacity and the added raw occupancy, rather than assuming the two summaries can be optimized independently.

## What transfers to primes

Run lengths larger than the table entries are impossible on consecutive primes at these caps. Indeed, if a prime run starts above L+3, its prefix of L+1 comparisons cannot fill a prime wheel p≤L+3; for p>L+3 it has too few labels to fill it. Hence it would be an inadmissible path according to the exclusion. The finitely many smaller odd-prime starts are covered by the scan (their relevant endpoints are at most L+3+2H(L+2), below 3000). In the complete scan of labels ≤2,000,000 the maximum is eight comparisons at all ten caps, first attained at 55,793. The all-prime witnesses are not known to be consecutive primes. The gap between eight observed and the certified upper ceilings is a test for genuinely consecutive-prime information, not a widening of the all-prime search.

## Why the cap kills artificial wheel cycles

Suppose any fixed full-gap block of length t and positive total T repeats q times. The period seam alone contributes all labels x+jT for 0≤j≤q. Thus every prime p≤q+1 must divide T in any all-prime-admissible realization, or on actual prime labels all exceeding q+1. This test covers arbitrary repeated gap blocks, not just the alternating signed word. It gives (q+1)#≤T≤tB under full gap cap B, so q≤(1+o(1))log(tB) as tB tends to infinity, by the prime number theorem (the exact primorial bound is valid at every cap). For a zero-net signed period the gap block really repeats; for a nonzero-net signed period the seam moves quadratically and the conclusion does not follow. This sharpens the distinction between the [large weights of modular cycles](https://github.com/eliottcassidy2000/math/blob/f93d0e13273da89b06cfba45c9b0fb79bb2e0154/research/gilbreath_cold_sign_truncated_singular_mass_20261214.md) averaged over a full first-gap period and what a short integer gap interval can support. It does not constrain nonperiodic capped paths by the same logarithmic bound.

## Standalone replay (Node.js)

```js
const run = (m,H)=>{
  const N=m*H, a=new Int32Array(N),b=new Int32Array(N),ind=new Uint8Array(N),alive=new Uint8Array(N),dist=new Uint32Array(N);
  const u=new Uint8Array(m).fill(1); u[0]=0;
  for(let p=2;p<=m;p++) if(m%p===0&&u[p%m])for(let k=p;k<m;k+=p)u[k]=0;
  a.fill(-1);b.fill(-1);
  let n=0;
  for(let h=1;h<=H;h++) for(let r=0;r<m;r++) if(u[r]&&u[((r-2*h)%m+m)%m]){alive[(h-1)*m+r]=1;n++;}
  for(let i=0;i<N;i++)if(alive[i]){
    let h=Math.floor(i/m)+1,r=i%m;
    if(h>1){let j=(h-2)*m+(r+2*(h-1))%m;if(alive[j]){a[i]=j;ind[j]++;}}
    if(h<H){let j=h*m+(r+2*(h+1))%m;if(alive[j]){b[i]=j;ind[j]++;}}
  }
  let queue=new Int32Array(n),k=0,l=0,depth=0;
  for(let i=0;i<N;i++)if(alive[i]&&!ind[i])queue[l++]=i;
  while(k<l){let i=queue[k++];depth=Math.max(depth,dist[i]);for(let j of [a[i],b[i]])if(j>=0){dist[j]=Math.max(dist[j],dist[i]+1);if(--ind[j]===0)queue[l++]=j;}}
  return {m,H,n,remain:n-l,depth,a,b,ind,queue,n,l};
};
const isPrime = n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p==0)return false;return true};
const exact = function exact(m,H,g,L, baseMax=17){
 const down=new Uint16Array(g.a.length);for(let k=g.l-1;k>=0;k--){let i=g.queue[k];down[i]=Math.max(g.a[i]<0?0:1+down[g.a[i]],g.b[i]<0?0:1+down[g.b[i]]);}
 const pp=Array.from({length:L+3},(_,i)=>i).filter(p=>p>baseMax&&isPrime(p));const all=pp.map(p=>(1n<<BigInt(p))-1n); 
 const cell=Array.from({length:2*H*(L+1)+1},(_,x)=>pp.map(p=>1n<<BigInt(x%p)));
 let count=0,hs=[];
 function walk(i,k,x,mask){count++;if(k===L)return true;
   for(let j of [g.a[i],g.b[i]])if(j>=0&&down[j]>=L-k-1){
     let h=Math.floor(j/m)+1,y=x+2*h,Z=mask.map((q,t)=>q|cell[y][t]);
     if(Z.some((q,t)=>q===all[t]))continue;hs.push(h);if(walk(j,k+1,y,Z))return true;hs.pop();
   }return false;}
 for(let k=0;k<g.l;k++){let i=g.queue[k];if(down[i]<L)continue;let h=Math.floor(i/m)+1,x=2*h;hs=[h];if(walk(i,0,x,all.map((_,j)=>1n|cell[x][j])))return {hs,count};}
 return {hs:null,count};
};
const actual = function actual(limit){
const c=new Uint8Array(limit+1);for(let p=2;p*p<=limit;p++)if(!c[p])for(let n=p*p;n<=limit;n+=p)c[n]=1;
let P=[];for(let p=2;p<=limit;p++)if(!c[p])P.push(p);
let out=[];
for(let H=7;H<=16;H++){let old=-100,k=0,b=0,loc=0,found=0;for(let i=1;i<P.length;i++){if(P[i-1]<=2)continue;let g=(P[i]-P[i-1])/2;if(g>H){old=-100;k=0;continue;}if(Math.abs(g-old)===1)k++;else{loc=i-1;k=0;}if(k>b){b=k;found=P[loc];}old=g;}out.push([H,b,found]);}return out;};

const table = [26,32,32,32,51,51,59,72,72,82];
for(let H=7;H<=16;H++){
 const g=run(255255,H), L=table[H-7];
 if(g.remain!==0)throw Error("initial wheel has a cycle");
 const yes=exact(255255,H,g,L),no=exact(255255,H,g,L+1);
 if(!yes.hs || no.hs)throw Error("maximum");
 console.log(H,g.depth,L,no.count,yes.hs.join(","));
}
const scan=actual(2000000);
if(scan.some(([,b,loc])=>b!==8||loc!==55793))throw Error("prime scan");
console.log(scan);
```
