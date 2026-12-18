# Straight odd-path synchronization has a two-step loss at cap eighteen

Extend the [even-cap ten proof](https://github.com/eliottcassidy2000/abstract-structures/blob/34fdef0194adad61749e390e0d8b9f9eb31e30ee/abstract-concepts/gilbreath-left-comb-realization-sharp-cap-ten.md) and the [cap twenty and twenty-two examples](https://github.com/eliottcassidy2000/math/blob/253a48844b050428e6e7cb491e0730a80eabbee1/research/gilbreath-left-comb-sharp-caps-twenty-twenty-two.md). Here the unknown odd input 1+2x is the leftmost entry. Its actual even suffix is bounded by 2b. Let h(s) be the largest h for which one suffix synchronizes all x=0,…,h to height 1 in s folds.

For **cap 18** (b=9), the exact answer is:
```
s≤4:       h=2^s−1
s=t+4:     h=9t+15       for 1≤t≤5
           h=9t+14       for 6≤t≤11
           h=9t+13       for t≥12 .
```
The eventual loss is two *indices*, i.e. four height units, not the one-index loss at caps 20 and 22. For **cap 30** (b=15), the answer is 2^s−1 for s≤4, then 15t+15 for 1≤t≤7, then 15t+14. At b=6,7,8,12,13,14,16 the free bound is attained at every horizon. These are actual bounded suffixes in the left-comb model, not assertions about prime suffixes.

## Reachable tail states and the certificate

Let q=ceil(log₂ b), s=t+q. At s≤q the descending dyadic suffix gives 2^s−1. The free maximum for t≥1 is bt+2^q−1, with t copies of b then q descending powers of two, by the [free-drive bound and equality argument](https://github.com/eliottcassidy2000/abstract-structures/blob/34fdef0194adad61749e390e0d8b9f9eb31e30ee/abstract-concepts/gilbreath-left-comb-realization-sharp-cap-ten.md). For s≤q, the largest needed slope 2^(s−1) is at most b.

Write G(z)=(z₀,|z₁−z₀|,|z₂−z₁|,…). A left boundary beginning with L maximal siblings b forces the normalized raw prefix (b,0^(L−1)), by the all-extreme maximum test and Pascal inversion. For a remaining tail z of length w, after L−1 folds the row is (b,G^(L−1)z). One can therefore test the terminal drive from (b,y) where y ranges over the image of G^(L−1) on [0,b]^w. Compute the functional graph of G and delete vertices of zero indegree. A transient vertex has an exact maximum backward path length, computed in topological order, and is reachable after precisely the lengths 0 through that maximum. A cycle vertex is reachable after every length by rotating its cycle.

For the free optimum take w=q,L=t. The maximum backward length of a realizing terminal state is 4 at b=9 and 6 at b=15, hence the stated free thresholds. For b=9, checking the next lower capacity also has a small fixed-state test. If the target is bt+2^q−2, the first t siblings must have total deficit at most one from bt: through the first t folds each reachable interval still contains zero, with upper endpoint at least the initial endpoint minus the sum of the chosen siblings. A direct check is that before each such fold the endpoint is at least b, so f_k(x)=max(x−k,k−x−1) maps this full interval to one starting at zero. The last q folds are at most two-to-one at each step, so their input interval can contain at most 2^q values. Before any sibling b, all earlier siblings must themselves be 0 or b. Since a zero costs b>1, the first t−1 siblings are b. Now take w=q+1=5,L=t−1 for t≥2. There are 35 terminal states from (b,y) whose last five drives synchronize 0 through 23; none is cyclic, and their largest backward length is 9. Thus the one-index loss is attainable up to t=11 and impossible thereafter. The stable length-four tail (3,1,1,0) yields drives (6,4,2,1), synchronizing [0,13]; its G-cycle realizes that same tail after any corridor length. Likewise b=15 uses tail (8,5,0,0) and drives (7,4,2,1), synchronizing [0,14]. Prepending each maximal drive extends these intervals by b, as their endpoint is at least b−1.

## Why only powers of two appear in the periodic part

This holds at all b and all tail widths, independently of the scan. If the first j coordinates are eventually P-periodic, then sampling the next coordinate once per period gives a composition of maps z↦|z−u|, a 1-Lipschitz map of the finite chain [0,b]. Distances on a periodic orbit of such a map are preserved: iterate any one of its Lipschitz inequalities around a whole cycle. An isometry of a finite subset of a line is either the identity or reversal. So this sampled orbit has period ≤2, and becomes periodic after at most b sampled steps. Starting from the fixed first coordinate, every width-w tail reaches a cycle of period dividing 2^(w−1), with transient at most b(2^(w−1)−1). The exact times above use the much tighter finite predecessor census, not the general upper bound.

## Exact replay

```js
function scan(b,w,test) {
 const R=b+1,N=R**w,U=Array.from({length:w},(_,i)=>R**i);
 const to=new Int32Array(N),deg=new Int32Array(N),dep=new Int32Array(N),Q=new Int32Array(N);
 const digits=z=>U.map(u=>Math.floor(z/u)%R);
 for(let z=0;z<N;z++){
  const x=digits(z);let y=x[0];
  for(let i=1;i<w;i++)y+=U[i]*Math.abs(x[i]-x[i-1]);
  to[z]=y;deg[y]++;
 }
 let t=0,j=0;for(let z=0;z<N;z++)if(!deg[z])Q[t++]=z;
 while(j<t){const z=Q[j++],y=to[z];dep[y]=Math.max(dep[y],dep[z]+1);if(!--deg[y])Q[t++]=y;}
 const drives=z=>{let a=[b,...digits(z)],v=[];while(a.length){v.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return v.slice(1);};
 let max=-1,cnt=0;
 for(let z=0;z<N;z++)if(test(drives(z))){cnt++;max=deg[z]?Infinity:Math.max(max,dep[z]);}
 return [max,cnt];
}
const eq=(v,w)=>v.join()===w.join();
const ok=(word,h)=>{
 for(let x=0;x<=h;x++){let y=x;for(const k of word)y=Math.max(y-k,k-y-1);if(y)return false;}
 return true;
};
for(const [b,q,T] of [[5,3,2],[6,3,Infinity],[7,3,Infinity],[8,3,Infinity],
 [9,4,4],[10,4,2],[11,4,1],[12,4,Infinity],[13,4,Infinity],[14,4,Infinity],[15,4,6],[16,4,Infinity]]){
 const target=Array.from({length:q},(_,i)=>2**(q-1-i));
 if(scan(b,q,v=>eq(v,target))[0]!==T)throw Error("free optimum "+b);
}
if(scan(9,5,v=>ok(v,23)).join()!=="9,35")throw Error("near-optimal cap 18");
function cycle(b,z,word,h) {
 const G=x=>x.map((v,i)=>i?Math.abs(v-x[i-1]):v);
 let x=z;
 for(let k=1;k<=2**(z.length-1);k++){x=G(x);if(eq(x,z))break;}
 if(!eq(x,z))throw Error("cycle");
 let a=[b,...z],d=[];while(a.length){d.push(a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 if(!eq(d.slice(1),word)||!ok(word,h))throw Error("witness");
}
cycle(9,[3,1,1,0],[6,4,2,1],13);
cycle(15,[8,5,0,0],[7,4,2,1],14);
```

The cap-18 change occurs in the shared suffix rather than in the freely chosen drive sequence. No arbitrary-path or actual-prime synchronization claim follows.
