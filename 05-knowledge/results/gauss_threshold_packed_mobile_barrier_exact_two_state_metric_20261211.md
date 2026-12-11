# Crossing signed threshold barriers has an exact two-state cost

In the K₂,b threshold flip chart, mark the two comparisons in each column U_j,V_j. A word is legal if every prefix has nested row neighborhoods, equivalently if it has no simultaneously open U-first and V-first columns. View each column as the interval between its two occurrences, with sign determined by which occurs first. Opposite signs cannot overlap. This is the same chart as [Euler's pair-projection counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796983549687119) and [Hadamard's packet detours](hadamard_threshold_independent_flop_detours_20261211.md), but the endpoints below are packed pairs with every individual column's sign the same at the two ends.

Pack m positive mobile columns as adjacent pairs, and pack n barrier columns in signed order σ∈{+,−}ⁿ. Compare the two legal orders

    (mobile block) (barrier block)    and    (barrier block) (mobile block),

preserving each block's internal order and every column's sign. Write r₋(η) for the number of negative runs of a sign word η. The exact legal adjacent-swap distance is

    4mn + 2 min_η [ d_H(σ,η) + m r₋(η) ].

The two terms have separate meanings: every cross-block endpoint pair has to swap; the minimum prices temporary flips of barriers versus repeated orientation changes of the mobile columns. This is a statement about the threshold arrangement, not higher-dimensional Segre resolutions.

## Lower bound, even with arbitrary interleavings

Consider any route. Let S be the set of barriers that ever reverse their own endpoint order. Since initial and final signs agree, the barriers in S each cost at least two within-column swaps. Remove their signs from σ and retain the word σ\S. Its consecutive opposite-sign run representatives have a fixed left-to-right order throughout the route: each neighboring pair of representatives is disjoint forever and an adjacent swap cannot reverse the ordering of disjoint opposite-sign pairs. By transitivity those representatives stay in order even if other same-sign barriers braid.

Choose one labelled endpoint in each representative and one in a given mobile column. The mobile endpoint starts before them all and ends after them all. Its first passage across these fixed-order endpoints occurs in that order. An adjacent swap of endpoints from two different columns can occur only with equal column signs, since with opposite signs the two intervals must be disjoint on both sides of the swap. Thus every mobile column must have negative sign at each retained negative run, and positive at every intervening retained positive run. Since it starts and ends positive, it costs at least 2r₋(σ\S) within-column swaps.

This gives a lower bound of 2(|S|+m r₋(σ\S)) beyond the required 4mn cross swaps. Fill the deleted slots with signs so they create no new negative runs, using the adjoining retained runs; if all slots are deleted use all plus. The filled word η has r₋(η)=r₋(σ\S) and d_H(σ,η)≤|S|. Therefore this lower bound is at least the displayed minimum. The proof does not suppose that the barriers stay ordered, that each changed sign is flipped just twice, or that mobiles travel one at a time.

## A matching route and a two-state inverse

Choose a minimizing η. While the barrier pairs are packed and disjoint, temporarily flip exactly the barriers at which η differs from σ. Move the rightmost mobile through the barrier, then the next rightmost, and so on. Each time a mobile pair crosses its next barrier pair, make its sign agree first, then exchange the two adjacent packed pairs with four endpoint swaps. All intermediate overlaps involve only the two equal signs. Per mobile, change sign twice per negative run, restoring positive at the end. Finally restore the temporarily flipped barriers. This uses exactly 4mn cross swaps and twice the minimum additional moves.

The minimum is a two-state dynamic program: for each next slot charge one if its proposed sign differs from σ, plus m only for a +→− transition; start with previous sign +. So even when the route graph has factorial size, the exact answer for this crossing needs a linear scan.

For a single mobile, deleting or changing one barrier sign can reduce the number of negative runs by at most one; hence the formula simplifies to 4n+2r₋(σ). An alternating barrier of length 2k−1 starting and ending negative therefore costs 10k−4. The opposite-sign reversal graph is only a star and has vertex-cover number one, but **2k temporary within-column flips are forced**. For multiple mobiles it can be cheaper to change a positive separator temporarily: with three mobiles and σ=----+----, merging the two negative runs gives exact distance 116 rather than 120 from keeping all barrier signs fixed.

As a related structural fact, within a fixed orientation assignment and fixed left-right order for every opposite-sign pair, all legal words are exactly the linear extensions of one poset: orient each column's endpoints, and place both endpoints of the earlier opposite-sign column before both of the later one. They form an isometric connected set for ordinary inversion distance. It is changing the inter-group precedence, not moving inside one such poset fiber, that creates this cost.

## Exact replay

The first replay compares the formula with ordinary BFS on the full legal order graph for every block-crossing case through four columns (22 endpoint pairs). The second builds and checks every literal adjacent swap on 5,110 routes with up to nine barriers and seven mobiles.

~~~js
function enumL(b){
 const A=[];function step(p,M,U,V){if(p.length===2*b){A.push(p);return;}
 for(let i=0;i<2*b;i++)if(!(M>>i&1)){const j=i%b, bit=1<<j, nu=i<b?(V&bit?U:U|bit):U&~bit, nv=i>=b?(U&bit?V:V|bit):V&~bit;
 if(nu&&nv)continue;step(p.concat(i),M|(1<<i),nu,nv);}}
 step([],0,0,0);return A;
}
function metric(b){
 const A=enumL(b),mp=new Map(A.map((a,i)=>[a.join(","),i]));
 const ed=A.map(a=>Array.from({length:a.length-1},(_,j)=>{const x=a.slice();[x[j],x[j+1]]=[x[j+1],x[j]];return [mp.get(x.join(",")),a[j]%b===a[j+1]%b?a[j]%b:-1];}).filter(x=>x[0]!==undefined));
 const ori=a=>a.reduce((s,x,i)=>x<b&&a.indexOf(x+b)<i?s|(1<<x):s,0);
 const oriA=A.map(ori);
 function go(s,t,order){const start=mp.get(s.join(",")),end=mp.get(t.join(","));
 const Q=[start],ds=new Int32Array(A.length).fill(-1);ds[start]=0;
 for(let i=0;i<Q.length;i++){const u=Q[i];if(u===end)return ds[u];for(const [v,bx] of ed[u]){
   if(ds[v]>=0)continue;
   if(order&&bx>=0){const k=order.indexOf(bx);if(k<0||((oriA[u]^oriA[start])>>bx&1)||order.slice(0,k).some(l=>!((oriA[u]^oriA[start])>>l&1)))continue;}
   ds[v]=ds[u]+1;Q.push(v);
 }}return Infinity;}
 return {A,go,ori};
}
function score(m,S){let a=0,b=1e9;for(const x of S){const pa=a,pb=b;a=Math.min(pa,pb)+x;b=Math.min(pb,pa+m)+1-x;}return Math.min(a,b);}
function ends(m,S){const b=m+S.length,P=Array.from({length:m},(_,i)=>[i,i+b]).flat(),
 B=S.flatMap((x,i)=>x?[i+m+b,i+m]:[i+m,i+m+b]);return [P.concat(B),B.concat(P)];}
let checks=0,max=0;
for(let b=2;b<=4;b++){
 const g=metric(b);
 for(let m=1;m<b;m++){const n=b-m;
  for(let k=0;k<1<<n;k++){
    const S=Array.from({length:n},(_,j)=>k>>j&1),[P,Q]=ends(m,S),want=4*m*n+2*score(m,S);
    if(g.go(P,Q)!==want)throw Error(JSON.stringify({m,S,want}));
    max=Math.max(max,want);checks++;
  }
 }
}
for(let n=1;n<=13;n++)for(let m of [1,2,3,5,11]){
 const S=Array.from({length:n},(_,i)=>i%2===0?1:0);
 if(score(m,S)!==Math.ceil(n/2))throw Error("alternating");
}
console.log({checks,max,larger:[3,[1,1,1,1,0,1,1,1,1],4*3*9+2*score(3,[1,1,1,1,0,1,1,1,1])]});

function walk(m,S){
 const n=S.length,b=m+n,[P,Q]=ends(m,S),W=P.slice();
 let dp=[[0,[]],[Infinity,[]]];
 for(const x of S){
  const next=[];
  for(let c=0;c<2;c++){
   const options=dp.map(([d,w],i)=>[d+Number(c!==x)+(!i&&c?m:0),w.concat(c)]);
   next.push(options.sort((a,b)=>a[0]-b[0])[0]);
  }dp=next;
 }
 const [d,T]=dp.sort((a,b)=>a[0]-b[0])[0];if(d!==score(m,S))throw Error("two-state score");
 let moves=0;
 function legal(){let u=0,v=0;for(const x of W){const j=x%b,g=1<<j;if(x<b){if(v&g)v^=g;else u|=g;}else{if(u&g)u^=g;else v|=g;}if(u&&v)return false;}return true;}
 function swap(i){[W[i],W[i+1]]=[W[i+1],W[i]];moves++;if(!legal())throw Error("illegal lift");}
 function loc(j){return Math.min(W.indexOf(j),W.indexOf(j+b));}
 function set(j,neg){const i=loc(j);if(W[i+1]%b!==j)throw Error("nonpacked");if((W[i]>=b)!==!!neg)swap(i);}
 for(let j=0;j<n;j++)set(m+j,T[j]);
 for(let j=m-1;j>=0;j--){
   for(let k=0;k<n;k++){
    set(j,T[k]);const i=loc(j);
    if(loc(m+k)!==i+2)throw Error("not adjacent pairs");
    swap(i+1);swap(i);swap(i+2);swap(i+1);
   }
   set(j,0);
 }
 for(let j=0;j<n;j++)set(m+j,S[j]);
 if(W.join()!==Q.join()||moves!==4*m*n+2*d)throw Error("incorrect endpoint");
 return moves;
}
let routes=0;
for(let n=1;n<=9;n++)for(let k=0;k<1<<n;k++)for(const m of [1,2,3,5,7]){
 walk(m,Array.from({length:n},(_,j)=>k>>j&1));routes++;
}
if(routes!==5110)throw Error("bad route count");
console.log({routes});

~~~
