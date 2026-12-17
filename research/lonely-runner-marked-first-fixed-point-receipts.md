# Lonely Runner: first fixed points with exact arithmetic receipts

This is the fixed-input counterpart to the [Kleene and pair-sum comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/e66bed2c0e7076d1cbd53ce1af2968ea2fbf2825/concepts/guarded-computation/kleene-tensor-lifts-and-lonely-runner-pair-sums.md). Rather than pick a candidate maximizer and then certify it, let one guarded iteration construct either the first feasible time at a prescribed radius or a covering certificate on the same physical time circle. This result does not establish the universal Lonely Runner inequality.

For positive integer speeds S and target radius 1/n, n≥2, speed v forbids the open intervals I(v,k)=((nk−1)/(nv),(nk+1)/(nv)) on the real lift of the circle. Mark each by its actual (v,k). At a rational frontier x define F(x) as the maximum of x and the right ends of all intervals strictly containing x.

* F is a nondecreasing lift with F(x+1)=F(x)+1. If x≤y<F(x), an interval attaining F(x) is still open at y; for y≥F(x) the claim follows from F(y)≥y.
* Start at x=0 and replace x by F(x). If F(x)=x before 1, it is the **first** feasible time on [0,1], because the advancing chain overlapped strictly and covered [0,x). Its denominator divides nv for the last supplying v. Numerator nk+1 records the exact side of the crossing even if one later reduces the fraction.
* Otherwise the chain crosses 1 and gives a finite proof of failure at radius 1/n. Covering [0,1] requires strict forward overlap; touching at an endpoint cannot be treated as covering the endpoint. The greedy run uses the fewest intervals among anchored increasing-frontier chains: each other one-step advance is bounded by F, and induction uses monotonicity.
* A progress step below 1 chooses one of at most Σv actual right endpoints in (0,1), and never chooses it twice. It takes at most Σv+1 moves and only retains one running rational and the optional receipt list. Each advance uses at most one test per speed: the nearest integer k to vx is the only candidate, since 1/n≤1/2. The bit complexity is polynomial in the output length and the bit lengths of the named speeds, but no polynomial-in-input-length bound is claimed.

For the arithmetic comparison on a shared denominator, when x=(nh+1)/(nu) comes from (u,h), an interval (v,k) is eligible precisely when

    |v(nh+1)−nuk| < u,

and advances to y=(nk+1)/(nv). Consequently the transition uses the same named two-speed determinant every time; replacing each speed by an independent residue histogram cannot verify the chain. The next receipt has the same strict rule in the new frame, giving a simple graph on the marked right endpoints and the initial 0. On the circle the only fixed points are the actual feasible times. For existence at the requested radius it is unnecessary to use the larger pair-sum grid that computes the maximum itself.

For example with speeds {1,2,3,4,5} and n=6 the iteration starts 0→1/6 and stops, since the five distances at 1/6 are ≥1/6. It lands at the composite denominator itself, without a prime-power grid. At the same speeds and n=5, it returns a full covering chain instead. This separates a terminating arithmetic construction from the weaker assertion that a self-referencing checker has a fixed program index.

Replay compares the actual first gap against an independently enumerated list of all right ends on [0,1), for 12,584 speed-bank/radius combinations. It also checks the strict overlap of every returned edge.

```js
function advance(S,n){
 let a=0,b=1, path=[];const maxSteps=1+S.reduce((m,v)=>m+v,0)+S.length;
 while(a<b){let A=a,B=b,mark=null;
 for(const v of S){const k=Math.floor((2*v*a+b)/(2*b));if(n*Math.abs(v*a-k*b)>=b)continue;
 const c=n*k+1,d=n*v;
 if(c*B>A*d){[A,B]=[c,d];mark=[v,k];}}
 if(!mark)return {time:[a,b],path};
 [a,b]=[A,B];path.push(mark);if(path.length>maxSteps)throw Error('guard');
 }return {time:null,path};}
function* comb(k,v=1,s=[]){if(!k){yield s;return;}for(let a=v;a<=12;a++)yield* comb(k-1,a+1,s.concat(a));}
function replay(){let yes=0,no=0;
for(let m=2;m<=5;m++)for(const S of comb(m))for(let n=2;n<=9;n++){
 const pass=(a,b)=>S.every(v=>{let q=v*a%b;return n*Math.min(q,b-q)>=b});
 const ends=S.flatMap(v=>Array.from({length:v},(_,k)=>[n*k+1,n*v])).sort(([a,b],[c,d])=>a*d-c*b);
 const first=ends.find(([a,b])=>pass(a,b));const out=advance(S,n);if(!!first!==!!out.time||first&&first[0]*out.time[1]!==first[1]*out.time[0])throw Error('first gap');
 if(first)yes++;else no++;
 let a=0,b=1;for(const [v,k] of out.path){let A=n*k+1,B=n*v;if(!(n*Math.abs(v*a-k*b)<b&&A*b>a*B))throw Error('edge');[a,b]=[A,B];}
}return {yes,no};}
console.log(replay());
```
