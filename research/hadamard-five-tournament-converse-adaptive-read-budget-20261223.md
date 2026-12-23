# Five-site converse recognition: nine adaptive arcs versus ten fixed arcs

Circular pass 38, directory 000200. Read source abstract only; independent finite tournament decision geometry, not adaptive corruption or protocol methods.

Using the preceding graded odd-invariant note, n=5 has exactly two converse-odd invariant axes: cubic 3-star A=∑ scores³/6, and quintic E, the orbit sum of the oriented C4-with-one-leaf monomial, divided by its order-two stabilizer. Label the shape edges (0,1),(0,2),(0,3),(1,4),(2,4) with the orientation written. For each tournament sum its sign product over all 120 relabelings and divide by 2. The complete list of (A,E), after exact enumeration, is
```
(0,0), (8,24), (-8,-24), (8,-8), (-8,8).
```
Thus A alone decides self-converse vs non-self-converse, but E separates the two paired-converse types with the same A. Joint read identifies the signed pair or the single self-converse bucket without needing the individual self-converse classes.

**Exact physical query cost.** A query reads one named orientation, no rereading. The complete adaptive worst-case depth at n=5 is 9 for A or for self-converse recognition; 10 for E or for the joint pair read. All fixed banks deciding even the self-converse condition need 10 arcs. At n=4 the analogous cubic and self-converse reads both need all 6, even adaptively. So the five-vertex transition creates exactly one adaptive saved read, but not if the converse pair identity itself is needed.

Fixed lower bound has a simple certificate: on the 10-bit lexicographic edge order, masking with 1 flips arc (0,1). Bit words 2 and 3 have A values 8 and 0 respectively. By relabeling, every single omitted edge has such an ambiguity. No fixed bank missing any edge can distinguish the self condition.

The adaptive result is an exhaustive minimax certificate on partial assignments, not a claim that any chosen physical edge can be suppressed. For each partial assignment let R=0 if all full extensions give the same target; otherwise R=1+min_over_unused_edge max(R_0,R_1), proved by conditioning on its next query. This finite recursion is both necessary and sufficient. Exhaustive replay visits 58,985 partial states for the n=5 reads (out of 3^10=59049; constant subtrees terminate) and 729 states at n=4.

```js
function run(n){
 let E=[],I=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){I[i][j]=I[j][i]=E.length;E.push([i,j])}
 const N=1<<E.length,full=N-1;
 let ps=[];function perm(a,l){if(l===n){ps.push(a.slice());return}for(let j=l;j<n;j++){[a[l],a[j]]=[a[j],a[l]];perm(a,l+1);[a[l],a[j]]=[a[j],a[l]]}}
 perm([...Array(n).keys()],0);
 function s(mask,i,j){return ((mask>>I[i][j]&1)?1:-1)*(i<j?1:-1)}
 let A=[],B=[],joint=[],shape=[[0,1],[0,2],[0,3],[1,4],[2,4]];
 for(let mask=0;mask<N;mask++){
  let a=0;for(let i=0;i<n;i++){let d=0;for(let j=0;j<n;j++)if(j!==i)d+=s(mask,i,j);a+=d**3}a/=6;
  let b=0;if(n===5)for(let p of ps){let h=1;for(let [i,j] of shape)h*=s(mask,p[i],p[j]);b+=h}b/=2;
  A.push(a);B.push(b);joint.push(a+','+b);
 }
 function depth(values){let mem=new Map();
  function R(known,ones){let key=(known<<E.length)|ones;if(mem.has(key))return mem.get(key);
   let free=full^known,v=values[ones],hom=true;
   for(let x=free;x;x=(x-1)&free)if(values[ones|x]!==v){hom=false;break}
   if(hom){mem.set(key,0);return 0}
   let best=E.length;for(let x=free;x;x&=x-1){let e=x&-x;best=Math.min(best,1+Math.max(R(known|e,ones),R(known|e,ones|e)))}
   mem.set(key,best);return best
  }return [R(0,0),mem.size]
 }
 return {n,values:[...new Set(joint)],self:depth(A.map(a=>a===0)),A:depth(A),B:depth(B),joint:depth(joint)}
}
console.log(run(4),run(5));
```
The equality A=0 iff self-converse here follows from the prior odd invariant basis plus observed joint values: the invariant odd space is spanned by A,E, and every non-self-converse orbit has some odd function that is nonzero there. The complete quadratic/fifth motif table is the finite certificate. This is narrower than classifying larger tournaments.

Archive: adaptive mass-lattice third-order dead zone (discrete obstruction versus continuous), adaptive minimum-response punctured cover (read-tree lower bound), binary nuisance-bit adaptive coverage (query savings only for chosen target). Shannon's six-arc quadratic variation ladder reports the first active shape at size five; the present decision tree concerns actual converse-odd invariants of the whole tournament and specifies the exact extra arc required to read the second axis.
