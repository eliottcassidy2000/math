# Chan–Pak: the 23→25 seed needs a new mark to reach 25→27 on seven vertices

## The three moves act on a pointed state, not on its height

A state is a tournament T with one marked arc e; its two sheets are T and T^e, where e is reversed. Classify by ordered path count pair. Below we retain exactly (+2) throughout, i.e. (H(T),H(T^e))=(h,h+2).
* Deleting an unmarked vertex projects away its contacts in both sheets, and generally also changes their signed offset. In reverse it defines a constrained boundary value problem on the common shadow, not a unique inverse.
* Adding a vertex must use one common contact word in both sheets. The target forces two constraints: the absolute lower count and zero drift of the signed gain. The word is a real witness, not just an increment.
* Flipping an unmarked arc in both sheets changes the pair's boundary response. The marked arc itself toggles the two sheets. A fourth operation at the certificate level is to keep T and change which edge is the mark. It is not a new physical move: from the old upper sheet undo the old mark and flip the new one via the same lower T. Forgetting the mark is unsafe.

Exact attachment rule: if x_i=1 when the newcomer beats i, write S_i,E_i for counts of Hamiltonian paths of T starting/ending at i, and W_ij for ordered decompositions of all of T into two nonempty paths with first ending i and second starting j. Defining H=H(T),
 H(T+x) = H + Σ_i (S_i−E_i)x_i + Σ_ij W_ij(1−x_i)x_j.
End insertion contributes the linear term; a single internal newcomer sees just the two ports of the cut. Thus for two sheets, subtracting the corresponding quadratic polynomials is an exact signed-gain selector. For an old h→h+2 to reach target t→t+2 the same word must solve both P_T(x)=t and P_(T^e)(x)−P_T(x)=2. The 3+1 equal mixed rows in the rotating three-port construction are a symmetry reduction of this same formula, not an assumption on general boards.

## Exhaustive small-order result

Every six-vertex lower tournament can be put in a fixed Hamiltonian spine by Rédei. We seed from all 1024 such six-site presentations, all marked arcs allowed (including on spine). There are 92 presentations of a 23→25 marked pair, four pointed isomorphism classes. All distinct seven-site common-contact lifts still having gain +2 have lower heights
  23,41,47,71,75,89,115,131,137.
These are counts, not enumeration multiplicities.

For the full shared-mark walk use three moves: add a common vertex, delete the same vertex other than the two marked endpoints, and flip the same unmarked arc in both sheets. Normalize by simultaneous relabeling with marked lower arc oriented 0→1. Explore all orders up to seven, keeping gain +2; the vacuous lower-sheet cap 7!=5040 covers every count. From all four seeds there are 264 reachable pointed classes and **none** has height 25. The ordinary 25→27 marked pair does exist on seven vertices (none on six or below), and is inaccessible under those fixed-mark constraints; it is not a spectral gap.

Allowing a change of marked arc on the same lower board, the first peak enabling 23→25 to 25→27, with all lower sheets ≥23 and n≤7, is **75**. Even if we additionally allow promoting the old upper sheet to the new lower and choosing another +2 arc, peak 73 still fails. The four moves below give peak 75 (including both sheets, peak 77), and are shortest at that cap in the stated move model. Allowing retreats below 23 gives a different route at peak lower height 25, through heights 1 and 15.

## Explicit certificate without relabeling

The outgoing adjacency mask of vertex i is R[i]; the six original vertices are 0,…,5. Start R=[58,28,33,4,12,26], mark {0,1}. Add vertex 6 with outgoing mask 40 (beats 3 and 5). Then keep the lower board and change the mark to {2,6}. In both sheets flip {4,5}, then {1,5}. The fifth row is the target.

| Step | Lower row masks | Mark | Both heights | Paths lost / gained by its marked reversal |
|---|---|---|---|---|
| Seed | 58,28,33,4,12,26 | 01 | 23,25 | 7 / 9 |
| Add | 122,92,97,4,76,26,40 | 01 | 75,77 | 24 / 26 |
| Change mark | same lower board | 26 | 75,77 | 9 / 11 |
| Common flip | 122,92,97,4,108,10,40 | 26 | 69,71 | 10 / 12 |
| Common flip | 122,124,97,4,108,8,40 | 26 | 25,27 | 3 / 5 |

The paths that do not use the marked edge are counted once by deleting it, which independently checks the last column. Same pair of heights, very different lost/gained pools. In particular the new marked edge is incident to the newcomer: the addition has created a place to move the certificate, not merely a bigger numerical height. This is the legitimate fourth slot in the 3+1 dictionary: keep the freedom to choose *which local difference* carries the proof forward.

## Replay
```js
function H(R){
 const n=R.length, M=(1<<n)-1, d=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let v=d[m*n+i];if(v)for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m+b)*n+j]+=v;}}
 let h=0;for(let i=0;i<n;i++)h+=d[M*n+i];return h;
}
function flip(R,i,j){let T=R.slice();T[i]^=1<<j;T[j]^=1<<i;return T;}
function add(R,s){let n=R.length;return R.map((r,i)=>r|((s>>i&1)?0:1<<n)).concat([s]);}
function seed(){
 const n=6, E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 let hits=[];for(let a=0;a<1<<E.length;a++){
 let R=Array.from({length:n},(_,i)=>i<n-1?1<<(i+1):0);
 E.forEach(([i,j],k)=>{if(a>>k&1)R[i]|=1<<j;else R[j]|=1<<i;});
 if(H(R)==23)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(H(flip(R,i,j))==25)hits.push([R,i,j]);}
 return hits;
}
function del(R,k){let a=0;return R.filter((_,i)=>i!=k).map(r=> (r&((1<<k)-1))|((r>>(k+1))<<k));}
function en(R,i,j){
 const T=flip(R,i,j),out=[];
 for(let s=0;s<1<<R.length;s++){let A=add(R,s), B=add(T,s);out.push([s,H(A),H(B)]);}
 return out;
}

function canon(R,i,j){
  let n=R.length,x=(R[i]>>j&1)?i:j,y=x===i?j:i,a=Array.from({length:n},(_,k)=>k).filter(k=>k!==x&&k!==y);
  let best=1<<25, bestR; function visit(z){if(z===a.length){let p=[x,y,...a],mask=0,h=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)mask|=(R[p[u]]>>p[v]&1)<<h++;if(mask<best){best=mask;bestR=p.map(s=>p.reduce((t,r,k)=>t|((R[s]>>r&1)<<k),0));}return;}
  for(let k=z;k<a.length;k++){[a[z],a[k]]=[a[k],a[z]];visit(z+1);[a[z],a[k]]=[a[k],a[z]];}}
  visit(0);return [n*2**21+best,bestR];
}
function walk(lo,hi,hand){
 const seen=new Map(),queue=[], hs=new Set();let target=null;
 function take(R,i,j,from,act){const h=H(R);if(h<lo||h>hi||H(flip(R,i,j))!==h+2)return;const [key,T]=canon(R,i,j);if(seen.has(key))return;const obj={R:T,h,from,act,key};seen.set(key,obj);queue.push(obj);hs.add(h);if(h===25&&!target)target=obj;}
 for(const [R,i,j] of seed())take(R,i,j,null,"seed");
 for(const r of queue){let n=r.R.length; if(hand){for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==0||j!==1){take(r.R,i,j,r.key,['re-mark lower',i,j]);const U=flip(r.R,0,1);if(hand>1)take(U,i,j,r.key,['promote upper',i,j]);}}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==0||j!==1)take(flip(r.R,i,j),0,1,r.key,["flip",i,j]);
 if(n<7)for(let s=0;s<1<<n;s++)take(add(r.R,s),0,1,r.key,["add",s]);
 for(let i=2;i<n;i++)take(del(r.R,i),0,1,r.key,["delete",i]);}
 const route=[];for(let r=target;r;r=seen.get(r.from))route.unshift(r);
 return {hi,count:queue.length,hs:[...hs].sort((a,b)=>a-b),route};
}
for(const [lo,hi,mode] of [[1,5040,0],[23,73,1],[23,73,2],[23,75,2],[1,25,1]]){
 let s=walk(lo,hi,mode);console.log({lo,hi,mode,count:s.count,route:s.route.map(x=>x.h)});
}
const Q=[58,28,33,4,12,26], A=add(Q,40), B=flip(A,4,5), C=flip(B,1,5);
for(const [T,i,j] of [[Q,0,1],[A,0,1],[A,2,6],[B,2,6],[C,2,6]]){
 let D=T.slice();D[i]&=~(1<<j);D[j]&=~(1<<i);let a=H(T),b=H(flip(T,i,j)),g=H(D);
 console.log(T,[i,j],[a,b],[a-g,b-g]);
}
console.log([...new Set(seed().flatMap(([R,i,j])=>en(R,i,j).filter(([s,a,b])=>b===a+2).map(([s,a])=>a)))].sort((a,b)=>a-b));
```

[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). Prior repository work: [the three-port 3+1 theorem](three_plus_one_marked_boundary_transfer_20261208.md), [the ten-vertex transfer for ordered path covers](ten_vertex_quartet_seam_recursion_20261208.md), and [the prior 3/11 signed doubling chart](chanpak_signed_doubling_3_11_20261207/README.md). The finite relay is not an induction: a full proof still requires unbounded control of the absolute lower height while the gain survives, possibly by fresh marks.
