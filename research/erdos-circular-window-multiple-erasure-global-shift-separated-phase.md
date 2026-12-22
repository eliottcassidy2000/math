# Uniform circular windows: global erasure shift, separated phase rule, and two-success surcharge obstruction

Dec 22, 2026. Extends [Heraclitus's uniform-line exact shift](https://github.com/eliottcassidy2000/math/blob/8cb69c795fd66a6d742dd63fad5dc9432f390148/research/heraclitus-jordan-uniform-line-arbitrary-multicover-deletion-formula.md), [Parmenides's zero-slack one-erasure circle](https://github.com/eliottcassidy2000/abstract-structures/blob/5f35c42a5c23a57d1b345ea877bf873288f46525/abstract-concepts/shared-tuple-fault-separation-arbitrary-supports-and-circular-zero-slack.md), and [Cauchy's positive-slack one-erasure Beatty rule](https://github.com/eliottcassidy2000/math/blob/6dcfd54fdff5064144629b33410f2dd78b34491f/research/cauchy-jordan-uniform-circular-one-erasure-positive-slack-dag.md). Hadamard's randomized two-erasure mean is a complementary, not identical, optimization.

## Model and all-multiplicity lower bound

There are n cyclic registers and all n distinct named width-w intervals, 1≤w<n. Let C_r(e) be the minimum worst number of successful reads to cover each register at least r times with up to e announced erasures, where r+e≤w. Total attempts for pure cover are e+C_r(e); for t silent whole-tuple lies set r=t+1 and add t under degree feasibility w≥2t+e+1 (general live-cover law).

Put q=ceil(rn/w), slack s=qw-rn. Necessarily

    C_r(e) ≥ ceil((rn+e)/w).

Proof: at least q reads by total incidence. Write the cyclic sorted start labels x_i, extending x_(i+q)=x_i+n. Covering r-fold by q names is equivalent to x_(i+r)-x_i≤w for every i, because any gap of greater length leaves a register covered by fewer than r windows. The sum of these r-step gaps is rn, so each gap is at least w-s. Pin the first successful name x, and erase every attempted name in its clockwise successor band [x+w-s,x+w]. This uses at most s+1 erasures, and none of these names is x or a previous success. If e>s, no q-name r-cover containing x can exist, since its rth next name would have to be in that band. Thus require q+1. Because e≤w-r<w, the stated ceiling is exactly the two cases.

## Exact one-cover for every cyclic width and erasure budget

    C_1(e) = ceil((n+e)/w),  0≤e<w<n.

Proof (upper): choose a successful anchor, rotate it to 0, and extend greedily. At current start x with x+w<n choose the farthest surviving name ≤x+w, testing backward from x+w. Each step has positive advance since e<w. The shortfall from width w is exactly the number of erased labels in that descending search. Charged intervals do not overlap: if the previous target T exceeds the previous successful x by δ (δ failed names), the next target x+w has w-δ new labels after T; to descend back to T all w-δ must fail. Together with the δ already charged failures this would use w, impossible. Any erased names encountered before choosing the anchor are simply skipped if reached and charged only in the present disjoint band. The cumulative shortfall is therefore ≤e. After m=ceil((n+e)/w) successful starts (or earlier) the covered length is at least mw-e≥n. End when the circle is covered. Lower bound above. Thus the one-cover cost has exactly the same global shift as a line despite the extra live phase cost at zero slack.

## Exact separated-phase sector for any r,e

Suppose n=mw with m≥2, e≥1, and w≥r(e+1). Then

    C_r(e) = mr+1.

In particular this extends the one-erasure zero-slack theorem to arbitrary accepted fault counts in a nontrivial separated-phase range. The mixed recovery budget, when r=t+1 and w≥2t+e+1, is mr+1+e+t.

Proof: choose a successful anchor and set it to 0. Put d=e+1. Build r lanes, with starts y_(b,i) for b=0,...,m-1 and i=0,...,r-1. Start y_(0,0)=0; for b=0,i>0 greedily descend from target i d; for b>0 descend from target y_(b-1,i)+w. The named target bands [bw+id-e,bw+id] are mutually disjoint, since the separation of nominal positions is at least d both inside each block and across consecutive blocks (w≥rd). Each lane advances positively, at most w, and every start has bw+id-e≤y_(b,i)≤bw+id: the total backward shifts are charged to distinct erased names, hence ≤e. Early known erased names can be skipped, counted in this same ledger. All selected starts are strictly increasing in the block/lane order. They are in [0,n-d], so actual circular names remain distinct.

If these mr successful reads already cover r-fold, stop. Otherwise a later lane shift occurred (initial shifts alone followed by perfect width advances would have made complete phase classes), so at least one failure has been charged. Put δ=(m-1)w-y_(m-1,0). Try one additional successful start z descending from n-max(1,δ). At most the remaining uncharged failures can lie in the seam, so z≥n-e: indeed max(1,δ) plus the remaining failures is at most e when at least one earlier failure was charged. Also z>n-d and z≤y_(m-1,0)+w. No previous successful name is in this seam. Now all interior r-step gaps remain ≤w. Across the circular wrap the rth successor of y_(m-1,0) is z; that of y_(m-1,i), i≥1, is n+y_(0,i-1), giving gap at most w-d+e<w. The rth successor of z is n+y_(0,r-1), giving gap at most e+(r-1)d≤w-1. Thus all r-step gaps obey the cover condition. We paid only one additional success. The lower bound at slack zero is mr+1, so exact.

## A finite warning outside these sectors

The general lower bound is not always exact; even nominal+1 can fail for pure cover. Exhaustive minimax across 368 feasible cases 4≤n≤11, 2≤w<n, 1≤r<w and ≤3 erasures finds n=10,w=6,r=3,e=3 where q=5, worst static K=6, and live C=7. Thus two extra successes can be necessary. The case is at the pure-cover feasibility boundary; it is not a counterexample with t=r-1 silent lies since w=6<2t+e+1. In the 108 one-cover cases the exact formula above always holds. The wide-phase condition is sufficient rather than asserted necessary.

## Reproducible checks

Literal greedy policies, 47,048 small one-cover fault sets and 4,000 seeded separated-phase runs:

```js
function phaseStrategy(n,w,r,e,D){
 let m=n/w,d=e+1;if(n%w||w<r*d)throw Error("outside");
 let tried=new Set(),S=[];function query(x){x=(x%n+n)%n;if(tried.has(x))return false;tried.add(x);if(D.has(x))return false;S.push(x);return true}
 let a=0;while(!query(a))a++;
 let starts=Array.from({length:m},()=>Array(r));starts[0][0]=0;
 let used=0;
 for(let b=0;b<m;b++)for(let i=0;i<r;i++){
 if(b===0&&i===0)continue;
 let target=b?starts[b-1][i]+w:i*d,x=target;
 while(!query(a+x)){x--;used++;if(used>e)throw Error("duplicate/fault charge")}
 starts[b][i]=x;
 }
 function covered(){return Array.from({length:n},(_,i)=>S.filter(x=>(i-x+n)%n<w).length).every(x=>x>=r)}
 if(!covered()){let shift=(m-1)*w-starts[m-1][0],x=n-Math.max(1,shift);while(!query(a+x)){x--;if(x<n-e)throw Error("seam");}}
 if(!covered()||S.length>m*r+1)throw Error("cover");
 return S.length;
}
function singleStrategy(n,w,e,D){
 let S=[],tried=new Set();const query=x=>{x=(x%n+n)%n;if(tried.has(x))return false;tried.add(x);if(D.has(x))return false;S.push(x);return true};
 let a=0;while(!query(a))a++;
 let x=0;
 while(x+w<n){let target=x+w,y=target;while(!query(a+y)){y--;if(y<=x)throw Error("stuck")};x=y}
 if(S.length>Math.ceil((n+e)/w)||!Array.from({length:n},(_,i)=>S.some(x=>(i-x+n)%n<w)).every(Boolean))throw Error("single");
 return S.length;
}
let count=0,max=0,seed=9131;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
for(let n=3;n<=11;n++)for(let w=2;w<n;w++)for(let e=1;e<w;e++)for(let mask=0;mask<(1<<n);mask++){let D=new Set();for(let i=0;i<n;i++)if(mask>>i&1)D.add(i);if(D.size>e)continue;singleStrategy(n,w,e,D);count++}
let wide=0;for(let m=2;m<=6;m++)for(let r=2;r<=5;r++)for(let e=1;e<=5;e++){let w=r*(e+1),n=m*w;for(let z=0;z<40;z++){let D=new Set();while(D.size<e)D.add(rnd(n));phaseStrategy(n,w,r,e,D);wide++}}
console.log({count,wide});
```

Independent minimax, searching the cover game rather than replaying these policies (the bit masks here are small):

```js
function run(n,w,r,e){
 const F=(1<<n)-1,pc=new Uint8Array(F+1);for(let x=1;x<=F;x++)pc[x]=pc[x>>1]+(x&1);
 const R=Array.from({length:n},(_,i)=>Array.from({length:w},(_,j)=>1<<((i-j+n)%n)).reduce((a,b)=>a|b,0));
 const cv=new Uint8Array(F+1);for(let x=0;x<=F;x++)cv[x]=Math.min(...R.map(y=>pc[y&x]));
 const d=new Uint8Array(F+1).fill(99);for(let x=0;x<=F;x++)if(cv[x]>=r)d[x]=pc[x];
 for(let x=1;x<=F;x++)for(let z=x;z;z&=z-1)d[x]=Math.min(d[x],d[x^(z&-z)]);
 let K=0;for(let x=0;x<=F;x++)if(pc[x]<=e)K=Math.max(K,d[F^x]);
 let L=K,states=0;for(;L<=n-e;L++){
 let memo=new Map();function ok(S,D){
 if(cv[S]>=r)return true;if(pc[S]>=L||cv[F^D]<r)return false;
 if(pc[S]+Math.ceil(R.reduce((a,y)=>a+Math.max(0,r-pc[S&y]),0)/w)>L)return false;
 let key=S+(F+1)*D;if(memo.has(key))return memo.get(key);let a=F^(S|D);
 if(pc[D]===e){for(let z=a;;z=(z-1)&a){if(pc[z]+pc[S]<=L&&cv[z|S]>=r){memo.set(key,true);return true}if(!z)break}memo.set(key,false);return false}
 for(let z=a;z;z&=z-1){let b=z&-z;if(ok(S|b,D)&&ok(S,D|b)){memo.set(key,true);return true}}
 memo.set(key,false);return false}
 let yes=ok(0,0);states+=memo.size;if(yes)break;
 }
 return {n,w,r,e,K,L,states}
}
let all=[];for(let n=4;n<=11;n++)for(let w=2;w<n;w++)for(let r=1;r<w;r++)for(let e=1;e<=Math.min(w-r,3);e++)all.push(run(n,w,r,e));console.log(all.length,all.filter(x=>x.L>Math.ceil(x.n*x.r/x.w)+1));
```

## Archive routes

- [March S329 staircase row/range rotated bases](https://github.com/eliottcassidy2000/math/commit/8ca4adba6fdc2dad65062bbc6e4d0cc36e16fe62) distinguishes two directions of the same triangle: choose a chronological lane and preserve its physical position rather than compressing by a count.
- [July S118 one-wrap residue walk](https://github.com/eliottcassidy2000/math/commit/38bf103295074c2fb5a6c53c53bd666b83e065b5) has an explicit Euclidean wrap partner; here a single seam window joins all shifted lanes.
- [July S223 coprime-interval return semigroup](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11) distinguishes periodic endpoint returns from arbitrary interval coverage. Our exact zero-slack periodic starts break only at a named erasure.

These are exact named tuple support results, not conclusions on prime adjacency or Rule 30 center behavior.
