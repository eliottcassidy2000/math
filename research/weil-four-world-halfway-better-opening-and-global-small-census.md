# A better halfway opening, and an exact all-pair subfrontier

In the [isometric four-world family](https://github.com/eliottcassidy2000/abstract-structures/commit/13374897c81270dbfdda60a9dcf790ea5ad114f9), take t=2n lies and the halfway choice s=n (n≥1). The available nonconstant types are n flags on each pair of rivals, n flags common to all three, and n+1 private to each rival. The [previously priced mixed opening](https://github.com/eliottcassidy2000/math/commit/8bb98bbe163fc9feee62af52935ea83b5dddda80) costs 41 at n=6. A different opening costs **39**, which is the global optimum at this n. The global optimum is 6n+3 for 1≤n≤6 by the finite replay below.

More generally open on **all three pair groups**, hold back every all-rival flag, and read r=ceil((n+1)/7) private flags of **each** rival. The exact two-batch optimum within first batches reading all pair flags, no all-rival flags and at most n private flags per rival is
```
6n+2+ceil((n+1)/7).
```
This is an upper bound on the unrestricted optimum for larger n, not a global claim there.

## Tail accounting

For any first report let w be its number of ones. Baseline is already excluded if w>2n. Write k_i for private flags opened for rival i, and h_i for first-batch ones on flags *outside* its support. Then rival i is still viable precisely if w−2h_i≥k_i. After allowing all n common flags in the tail its private demand is the positive part of n+1−k_i−2h_i. The tail can pay for those demands independently; whenever a positive exclusive demand would remain after reading all common flags it cannot be paid more cheaply by dropping a common flag.

For the balanced r-opening, if at most two private demands are positive, their total is at most 2(n+1−r). If all three are positive all rivals are viable. Let z be the number of ones on private flags. The sum of h_i is w+z: a pair flag is outside one support, a private flag outside two. Summing the three viability inequalities therefore gives w−2z≥3r. With all three positive the private demand is at most 3(n+1−r)−6r. Including the opening and n common tail flags gives max(6n+2+r,7n+3−6r), equal to 6n+2+r at r=ceil((n+1)/7).

For a lower bound within this all-pair subfamily let r=max_i k_i. Consider the two rivals with the smaller private openings. Report ones on exactly the larger of their two private counts, but put those ones in their **shared pair group**, leaving all other reports zero. The two rivals survive and need n+1−k_i and n+1−k_j private replies after n common flags. Thus some branch costs at least 6n+2+r. If r≥ceil((n+1)/7), this settles it.

Otherwise put K=Σ k_i and choose w=K when the k_i have the same parity, or w=K+1 otherwise. Put all w ones in the pair flags, distributing them so the count h_i on the pair omitting i is at most floor((w−k_i)/2). The capacities of these three upper bounds sum to at least w. Since r≤floor(n/7), no pair capacity binds, w≤3r≤2n, and this report leaves all rivals alive with strictly positive private demand after the common flags. The branch costs 7n+3−2w≥7n+3−6r, which again meets the claimed lower bound.

## Global finite replay

For a general opening and report, each still-viable rival needs a residual distance one more than the sum of its remaining lie budget and the baseline's. The final batch is an exact three-demand covering problem: take common flags until their supply or every demand is exhausted; enumerate multiplicities of two pair types and minimize the third along its piecewise-linear one-variable cost; fill residual demands with private flags. For the third pair, the optimum is its feasible interval's clamped smaller residual endpoint. This rule follows directly from the cost x+(d_i−x)_++(d_j−x)_+. Every physical opening has one grouped representative; permuting the three rivals cannot change its worst cost. The preliminary test reports merely prune and never substitute for enumerating all first replies. In the six listed cases the 6n+2 feasibility test already fails, so the search need not consider any smaller budget. These are read costs, not a prime occurrence claim.

```js
function priceFull(n){
 const t=2*n, y=[0,n+1,n+1,n,n+1,n,n,n],A=[0,0,0,0,0,0,0,0],O=A.slice();let best=Infinity,opts=[],replays=0;
 const pc=s=>s===0?0:pc(s>>1)+(s&1);
 function pack(T,D,lim){ 
   let m=Math.max(...D);if(m<=0)return true;
   // A read of every available all-live flag can replace any other read.
   const q=Math.min(T[7],m);
   let d=D.map(x=>Math.max(0,x-q));lim-=q;if(lim<0)return false;
   // Closed feasibility: select pair multiplicities; fill remaining demands by singletons.
   for(let a=0;a<=Math.min(T[3],Math.max(d[0],d[1]),lim);a++)for(let b=0;b<=Math.min(T[5],Math.max(d[0]-a,d[2]),lim-a);b++){
      let l=Math.max(0,d[1]-a-T[2],d[2]-b-T[4]),h=Math.min(T[6],lim-a-b);
      const c=Math.min(h,Math.max(l,Math.min(d[1]-a,d[2]-b)));
      if(c<l)continue;
      let u=Math.max(0,d[0]-a-b),v=Math.max(0,d[1]-a-c),w=Math.max(0,d[2]-b-c);
      if(u<=T[1]&&v<=T[2]&&w<=T[4]&&a+b+c+u+v+w<=lim)return true;
   }return false;
 }
 function decide(k){
   const S=A.reduce((a,b)=>a+b,0), lim=k-S;if(lim<0)return false;
   const T=y.map((x,j)=>x-A[j]);
   const totals=[0,1,2].map(i=>A.reduce((s,b,j)=>s+(j>>i&1?b:0),0));
   function tst(w,o){const D=totals.map((d,i)=>d+w-2*o[i]<=t?2*t+1-2*w-d+2*o[i]:0);
      if(Math.max(...D)>lim)return false;
      if(!pack(T,D,lim))return false;
      return true;
   }
   for(let j=0;j<8;j++){
    let v=Math.min(t,A[j]);if(!tst(v,[0,1,2].map(i=>j>>i&1?v:0)))return false;
   }
   for(let a=1;a<8;a++)for(let b=a+1;b<8;b++){let u=Math.min(t,A[a]),v=Math.min(t-u,A[b]);
    if(!tst(u+v,[0,1,2].map(i=>(a>>i&1?u:0)+(b>>i&1?v:0))))return false;
   }
   function go(j,w,o){if(j===8)return tst(w,o);for(let a=0;a<=Math.min(t-w,A[j]);a++)if(!go(j+1,w+a,o.map((b,i)=>b+(j>>i&1?a:0))))return false;return true;}
   replays++;return go(1,0,[0,0,0]);
 }
 function canonical(){
  let K=A.join(',');for(let p of [[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]]){
   const B=A.map((_,j)=>A[p.reduce((s,i,k)=>s|((j>>k&1)<<i),0)]);
   if(B.join(',')<K)return false;
  }return true;
 }
 for(let k=3*t+2;k<=4*t+3;k++){
   function open(j,l){if(j===8){if(canonical()&&decide(k))opts.push(A.slice());return;}
     for(let a=0;a<=Math.min(l,y[j]);a++){A[j]=a;open(j+1,l-a);}}
   open(1,k);if(opts.length){best=k;break;}
 }
 return {n,best,replays,m:opts.length,opts:opts.slice(0,20)};
}
for(const [n,c] of [[1,9],[2,15],[3,21],[4,27],[5,33],[6,39]])
 if(priceFull(n).best!==c)throw Error('global opening census '+n);

```
