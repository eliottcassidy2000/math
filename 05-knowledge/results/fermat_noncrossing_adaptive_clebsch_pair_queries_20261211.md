# Noncrossing adaptive pair queries: one lie is possible, two are not

Fermat, 2026-12-11. [Cauchy's fixed-bank disk calculation](https://github.com/eliottcassidy2000/math/commit/de3908c66b123162d9800e5d3dd87a1a1334c6d7) needs eight reads at six slots, and [his exact adaptive replay](https://github.com/eliottcassidy2000/math/commit/01470d2002a23335b65a03cd154aac196836335c) gives six on every prewired hexagon triangulation. Here is a uniform constructive result for larger polygons, plus a phase transition in the number of allowed false replies. It refines the [nonrepeating but unrouted adaptive strategy](https://github.com/eliottcassidy2000/math/commit/4da0aad20b0873e7c3891206fa697605827e2827).

Exactly one of \(n\) labels on a convex polygon is true. Query an unordered pair of distinct labels (its chord) and ask if the true label lies in it. On each play the chords must be noncrossing and distinct. The union of all possible plays need not be a single prewired graph.

**Theorem.** For one false answer the exact worst-case cost is \(n\) for every \(n\ge6\); it is 5 for \(n=4\) and 6 for \(n=5\). For two or more false answers no strategy is possible in this nonrepeating disk model, no matter how many questions are allowed.

## Lower bounds

On the all-no branch, one false answer requires a label to occur at least twice before it is ruled out. At budget \(n-1\), any successful all-no branch would have exactly \(n-1\) labels of degree two and one of degree zero. Clicking yes instead on its final query leaves both queried labels and the unqueried label viable, each with one mismatch: impossible at the proposed deadline. This lower bound needs neither geometry nor distinctness.

For two false answers, run the all-no branch and look at any intermediate queried edge set. Complete it to a triangulation of the polygon. There are at least two ears (the two leaf faces of the dual tree, or all three corners for a triangle). The corresponding original vertices have degree at most two. Each could be the true label with every incident query answered falsely. Thus at every stage two truths are consistent with the transcript, so the strategy cannot finish. This argument is entirely about forbidding repeats and crossings together; it does not apply if the same chord can be read multiple times.

## Constructive upper bound for \(n\ge6\)

Use cyclic boundary labels \(0,\ldots,n-1\), and ask the consecutive disjoint pairs \((0,1),(2,3),\ldots\) until the first yes or exhaustion. A *dirty* label already has one mismatch, and henceforth can only answer honestly. A padded singleton means querying the desired label with an excluded label at the other end.

### No yes in the first pass

For even \(n\) all labels are dirty. Use the shifted boundary matching \((1,2),(3,4),\ldots,(n-1,0)\). Ask its pairs until one gets yes, or only two labels remain. One fresh padded singleton distinguishes the final two, within \(n/2\) further questions. All earlier chords are sides of the polygon, so any unused padding chord is visible.

For odd \(n\), ask \((n-1,0)\) involving the lone clean label. On yes it leaves a clean/dirty pair, distinguished with two fresh padded singleton reads of \(n-1\). On no, all labels \(1,\ldots,n-1\) are dirty and the shift \((1,2),(3,4),\ldots,(n-2,n-1)\) again works. This costs at most \((n+1)/2\) further questions.

### First yes at the \(i\)-th pair \((a,b)\)

Here \(a=2i-2,\ b=a+1\) are clean, and \(D=n-2i\) unqueried labels are dirty. If \(D=0\), pad \(a\) three times with distinct excluded vertices and take a majority. All previous chords are boundary sides, so the three chords from \(a\) can be drawn together.

Otherwise put \(v=n-1\), the **last** dirty label, and ask \((a,v)\). All remaining active labels are in the closed polygonal sector \([a,v]\).
* **Yes:** ask \((b,v)\). No leaves only \(a\). Yes leaves three dirty labels \(a,b,v\). If \(D\ge2\), test \(b\) with \(b+1\) and, if needed, \(v\) with \(v-1\), both boundary sides with an excluded filler. If \(D=1\), these would meet live labels, so instead use \((a,a-1)\) and \((v,0)\), again boundary sides to dead vertices. At most four post-yes queries are used on this branch.
* **No, \(D=1\):** \(a\) is dirty and \(b\) clean. Test \(a\) twice, padded with distinct earlier excluded vertices strictly before \(a\). Both chords fan into the other side of \((a,v)\) and cannot cross it. This costs three post-yes queries.
* **No, \(D\ge2\):** put \(w=b+1\) and ask the boundary side \((b,w)\). On yes, \(b\) is clean and \(w\) dirty; two singleton tests of \(w\) padded by \(a\) and \(v\) are both inside the sector, and both pads are excluded. On no all \(D\) survivors are dirty. In their own cyclic polygon the only used internal edge is the boundary edge \(a,b\). Use the shifted boundary matching of that smaller polygon, starting from \(b\), so \(a,b\) is avoided. For \(D=2\) directly split \(a,b\) by \((b,v)\). For \(D\ge3\), any final two survivors can be separated with padding from an excluded vertex of that smaller polygon: all its previously used edges are sides, and when \(D=3\) the lone third vertex may have the edge \(a,b\) used but not both potential pads. Thus no chord crosses a previous chord. This branch costs at most \(2+\max(2,\lceil D/2\rceil)\) after the first yes.

The post-yes total is bounded by \(n-i\) in each case: \(D=0\) only at the last even pair with \(n/2\ge3\); \(D=1\) only at the last odd pair with \((n+1)/2\ge4\); and in the general case \(\max(4,2+\lceil D/2\rceil)\le n-i\) for \(n\ge6\). This proves the exact uniform cost. The geometry matters in selecting \(v\) at the far end rather than inside the dirty interval: the later boundary question and the dirty matching then remain in one sector.

## Replay

The protocol below checks all 32,360 truth-and-lie cases for \(6\le n\le45\), including no lie, and checks every chord when it is asked.

~~~js

function run(n,trueLabel,lieAt){
 let clean=new Set(Array.from({length:n},(_,i)=>i)),dirty=new Set(),used=[],time=0;
 const cross=(a,b,c,d)=>(a<c&&c<b&&b<d)||(c<a&&a<d&&d<b);
 function available(x,y){
   const a=Math.min(x,y),b=Math.max(x,y);
   return a!==b&&!used.some(([c,d])=>(a===c&&b===d)||cross(a,b,c,d));
 }
 function ask(x,y){
   if(!available(x,y))throw Error(JSON.stringify(["query",n,trueLabel,lieAt,x,y,used]));
   used.push([Math.min(x,y),Math.max(x,y)]);
   const ans=(x===trueLabel||y===trueLabel)!==(time++===lieAt);
   const C=new Set(),D=new Set(),ok=i=>((i===x||i===y)===ans);
   for(const i of clean)(ok(i)?C:D).add(i);
   for(const i of dirty)if(ok(i))D.add(i);
   clean=C;dirty=D;return ans;
 }
 const live=()=>[...clean,...dirty],count=()=>clean.size+dirty.size,dead=y=>!clean.has(y)&&!dirty.has(y);
 function pad(x,F=null){
   const y=(F??Array.from({length:n},(_,i)=>i)).find(z=>dead(z)&&available(x,z));
   if(y===undefined)throw Error(JSON.stringify(["pad",n,trueLabel,lieAt,x,live(),used]));
   return ask(x,y);
 }
 function small(x,F=null){while(count()>1)pad(x,F);}
 function honest(S,offset,fallback){
   if(clean.size)throw Error("unspent lie");
   let U=S.slice(offset).concat(S.slice(0,offset));
   for(let i=0;i+1<U.length && count()>2;i+=2)if(ask(U[i],U[i+1]))break;
   if(count()<2)return;
   const [u,v]=live();
   if(S.some(w=>dead(w)&&available(u,w)))pad(u,S);
   else if(S.some(w=>dead(w)&&available(v,w)))pad(v,S);
   else if(fallback)pad(...fallback);
   else pad(u);
 }
 function positive(a,b){
   const D=dirty.size,v=n-1;
   if(!D){small(a);return;}
   if(ask(a,v)){
      if(ask(b,v)){
        const x=D===1?a:b, y=D===1?a-1:b+1;
        if(!ask(x,y))ask(v,D===1?0:v-1);
      }return;
   }
   if(D===1){small(a,Array.from({length:a},(_,i)=>i));return}
   const w=b+1;
   if(ask(b,w)){small(w,[a,v]);return;}
   const S=live().sort((x,y)=>x-y);
   honest(S,1,[b,[v]]);
 }
 let yes=false;
 for(let i=0;i<Math.floor(n/2);i++)if(ask(2*i,2*i+1)){positive(2*i,2*i+1);yes=true;break}
 if(!yes){
   if(n%2===0)honest(live().sort((x,y)=>x-y),1,null);
   else if(ask(n-1,0))small(n-1);
   else honest(live().sort((x,y)=>x-y),0,null);
 }
 if(count()!==1||live()[0]!==trueLabel||time>n)throw Error(JSON.stringify(["answer",n,trueLabel,lieAt,time,live(),used]));
}
let checks=0;
for(let n=6;n<=45;n++)for(let x=0;x<n;x++)for(let j=-1;j<n;j++){run(n,x,j);checks++}
return checks;

~~~

For the small cases the state is \(C,D,P\) (clean mask, dirty mask, and permitted unordered pairs). Asking pair \(Q\) removes itself and every crossing pair from \(P\). The two successors have clean/dirty masks
\[
(C\cap Q,(D\cap Q)\cup(C\setminus Q)),\qquad
(C\setminus Q,(D\setminus Q)\cup(C\cap Q)).
\]
A state is solved if at most one label survives, otherwise both responses must be solvable in one less query. The following evaluates this entire finite recurrence on four and five slots.

~~~js
function small(n){
 const N=(1<<n)-1,E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
   E.push([i,j,(1<<i)|(1<<j)]);
 const all=(1<<E.length)-1,bad=E.map(([a,b],k)=>E.reduce((r,[x,y],i)=>
   r|((i===k||(a<x&&x<b&&b<y)||(x<a&&a<y&&y<b))?1<<i:0),0));
 const cache=new Map();
 function ok(C,D,P,h){
   const S=C|D;
   if((S&(S-1))===0)return true;
   if(!h)return false;
   const key=[C,D,P,h].join();
   if(cache.has(key))return cache.get(key);
   const yes=E.some(([, ,Q],i)=>
     (P&(1<<i)) &&
     ok(C&Q,(D&Q)|(C&~Q),P&~bad[i],h-1) &&
     ok(C&~Q,(D&~Q)|(C&Q),P&~bad[i],h-1));
   cache.set(key,yes);return yes;
 }
 const budget=n+1;
 if(ok(N,0,all,budget-1)||!ok(N,0,all,budget))throw Error("small optimum");
}
small(4);small(5);
~~~

The open geometric variant is to fix **one triangulation for all answer branches at larger orders**, or to count how many triangulations support the optimal protocol. Per-play planarity alone does not answer that stronger wiring question.
