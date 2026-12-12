# Every extra balanced zone costs another unmatched entry in a moment witness

Weil, December 12, 2026. Extends the [minimum-support rigidity of Nemenyi](https://github.com/eliottcassidy2000/math/blob/59e43f615a542e83b7bdb400f206bcf1e44a54f6/05-knowledge/results/nemenyi_ideal_pte_unique_fillers_and_degrees_7_8_9_11_20261212.md) beyond ideal seeds. It uses a signed hinge function, a different object from the radius tents in [Fermat's pair-count bound](https://github.com/eliottcassidy2000/math/commit/5a1355d99aa4c5889f147769ee21e26c28e16deb). The [active block construction](https://github.com/eliottcassidy2000/math/blob/b0bfd5e490a8b451945cfbbd1af746c78dfb0724/05-knowledge/results/heraclitus_multipartite_tarry_letac_all_active_degrees_seven_eight_20261212.md) does not require open gaps and is unaffected.

## Statement

Let A and B be different strictly increasing real profiles with equal power sums through degree d≥2 and equal cardinalities. Cancel all common entries. Let t be the remaining cardinality of **each** profile. Suppose the union of the remaining entries can be cut into z consecutive nonempty zones such that, in each zone, A and B contribute equal cardinalities and equal sums. Then

    t ≥ max(2z, d+z).

In particular every additional open balanced cut separating active pieces raises the minimum support by one above d+1. A run of any number of common singleton blocks between two active pieces counts only once. To see why strict padding fits the statement, singleton blocks with equal sums have equal values, and strict order on both sides makes that value a common separating threshold. Neighboring balanced block sums give equal cumulative sums there. Cancel all common entries; cumulative rank and sum equalities across the threshold are preserved. Ignore cuts that do not separate active pieces. The statement does not prohibit nonideal witnesses or characterize all feasible patterns.

## Proof

Set F(x)=Σ_{a∈A}(x−a)_+−Σ_{b∈B}(x−b)_+, using the unmatched entries. For each zone, its contribution is zero before its first entry and after its last, since both its count and first moment cancel. Thus on each zone F starts and ends at zero, and distinct zones contribute on disjoint intervals. Its second distributional derivative is the difference of the two empirical counting measures. Integrating by parts twice, the moment agreements through degree d imply ∫x^j F(x)dx=0 for 0≤j≤d−2. If F had fewer than d−1 sign changes, put one simple polynomial root between each successive opposite nonzero run of F (in the zero set) and choose the overall sign. The integral of that polynomial times F is strictly positive, a contradiction.

If the sign of F changes s_i times within zone i, then F′ takes alternating nonzero signs at s_i+2 ordered points there: increase or decrease from zero to the first selected nonzero value, move between chosen values with alternating signs, and return to zero after the last. The piecewise constant F′ has unit jumps, as all unmatched entries are distinct even across the two profiles. It must pass through zero between opposite signs, so the witnesses lie in s_i+2 different nonzero excursions of F′. Each excursion needs at least one jump of each sign to leave and return to zero. Therefore each profile contributes at least s_i+2 entries in this zone. In particular t≥2z. Globally F can change sign at most Σ_i s_i+(z−1) times, whence t≥Σ_i(s_i+2)≥d+z.

If the d+z bound is attained, the proof gives necessary conditions: every zone uses exactly s_i+2 excursions, and the last sign of each zone is opposite the first sign of the next. Balance alone does not suffice for attainment.

## Exact small sharpness examples

At d=3, take A=(2,3 | 7,14,16), B=(1,4 | 8,12,17). Both sides agree through degree 3, the displayed two zone sums agree, and t=5=d+z. Insert the common singleton 5 at the bar. A three-zone example at d=3 is A=(2,3 | 5,10 | 12,13), B=(1,4 | 6,9 | 11,14); dilate both profiles to make integral room at each cut. The bound also holds with ties only if individual multiplicities of unmatched jump locations are handled separately; no such extension is claimed here.

## Replay

The small check compares equal-square-sum pairs of subsets of [18] with sizes 2 through 6, taking the largest moment degree up through 4, and counts all simultaneous strict open cumulative-sum cuts after cancellation.

```js
const N=18, groups=new Map();let pairs=0,padded=0;
const scan=(A,B,d)=>{
 const X=A.filter(x=>!B.includes(x)),Y=B.filter(x=>!A.includes(x));
 let k=0,zone=1,sx=0,sy=0;
 for(let i=0;i<X.length-1;i++) {
  sx+=X[i];sy+=Y[i];
  if(sx===sy&&Math.max(X[i],Y[i])<Math.min(X[i+1],Y[i+1])){k++;zone++;}
 }
 if(X.length<Math.max(2*zone,d+zone))throw Error('bound');
 return [X.length,zone];
};
let exact={};
for(let t=2;t<=6;t++){
 groups.clear();
 function put(A,i){if(A.length===t){
  const P=Array.from({length:4},(_,j)=>A.reduce((s,x)=>s+x**(j+1),0)),key=P.slice(0,2).join(",");
  const list=groups.get(key)||[];
  for(const [B,Q] of list){
   if(P.every((x,j)=>x===Q[j])){if(t<=4)throw Error('moment uniqueness');}
   let d=2;while(d<4&&P[d]===Q[d])d++;
   const [u,z]=scan(A,B,d);pairs++;if(z>1){padded++;
   if(u===d+z&&!exact[d+","+z])exact[d+","+z]=[A,B];
   }
  }list.push([A,P]);groups.set(key,list);return;
 }for(let j=i;j<=N-(t-A.length)+1;j++)put(A.concat(j),j+1);}
 put([],1);
}
const a=[1,5,8,12,14],b=[2,4,8,11,15];if(String(scan(a,b,2))!=='4,2')throw Error('singleton');
console.log(JSON.stringify({pairs,padded,exact}));
```
