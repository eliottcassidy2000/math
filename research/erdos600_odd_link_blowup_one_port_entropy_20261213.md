# Odd-link equality allows one varying port per clone

The [odd-link atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/b916018d3755fd178a3e2aca99aec1d76159ef73) distinguishes a locally optimal matching from its global surface charge. The adjacent [pivot-charging card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) says to count independent directions rather than touched coordinates. Together they suggest asking what the odd-link equality can actually vary when the host is blown up. It turns out to allow arbitrary matrices on a perfect matching, but only one variable port at each individual cloned vertex.

## Model and exact result

Let H be the graph of a finite closed simplicial triangulation, every vertex link an odd cycle. Mark its facial triangles; if the host has no nonfacial triangles, they are all of its triangles. Write v,e,f for its numbers of vertices, edges, faces. Assume an orientation of H attains f−v/2 cyclic faces, as in the [mod-7 Farey certificate](https://github.com/eliottcassidy2000/math/commit/37cc48a9b041b9c4a67e5511c1b05e14b2ece3d1) and the [mod-11 and mod-13 witnesses](https://github.com/eliottcassidy2000/math/commit/dae64e2766e4898fabc782fdaef59f170e4eec10). Replace each vertex by t independent clones and each edge by a full bipartite graph. Let A_t be the number of orientations attaining the maximum cyclic *facial* count. Then:

1. The maximum is exactly (f−v/2)t³.
2. An orientation is extremal **if and only if** every clone has the following local form. Fix one representative arrow to each neighboring fiber. The resulting cyclic row of arrows has exactly one equal adjacent pair. At most one slot in that row may vary with the chosen neighbor clone, and that slot must touch the equal pair.
3. The exact leading entropy is
       
       (v/2)t² ≤ log₂ A_t ≤ (v/2)t² + (t/2) Σ_x log₂(6 deg_H(x)).
       
   In particular the mod-seven Farey map has log₂ A_t = 12t²+O(t). The leading term is attained by making twelve entire cross-edge matrices arbitrary. It does not mean every optimum arises from this single construction.

## Local equality and lifting

At a host vertex, record each incident arrow as in/out in cyclic link order and call a pair of successive equal entries a defect. The number of defects is odd because the link length is odd. A cyclic facial triangle contributes no defects; a transitive one contributes two, at its extremes. Thus each transversal (one clone per host vertex) loses at least v/2 faces. Uniformly sampling a transversal shows that the blown-up count is at most (f−v/2)t³, and a uniform-copy orientation of an optimal host attains it. Equality holds exactly when every transversal has one defect at each vertex.

Now fix a concrete clone x. Neighbor choices in different fibers are independent, so its possible cyclic rows make a Cartesian box in the binary cube. In a row with one defect, a single bit can be changed without adding defects only if it is one of the two ends of that defect. Changing both ends leaves their equality in place and creates two other defects. This proves the one-port rule and its converse. In particular one never needs to enumerate all transversals to test equality: read each star row and the per-slot sets of possible arrows.

In an optimal host orientation, record the extreme-to-extreme edge of each transitive face. Every vertex appears exactly once, so these edges form a perfect matching M. For each edge in M the other incident face is cyclic: if it were transitive, at least one of the two matched endpoints would again be an extreme. Reversing the matched edge exchanges which of its two faces is cyclic. Different matched edges cannot touch a common face. Consequently, in a blown-up copy, **each pair of matched fibers can be assigned an arbitrary matrix**, leaving all other pairs uniform. Each transversal still attains equality. This gives the lower count 2^((v/2)t²). The matching-swap proof does not assume that the various optimal host matchings have the same global charge; it starts with one actual optimal orientation.

For the upper count, choose an extremal orientation uniformly at random and look at the row of edges incident to each concrete clone. At degree d there are 2d choices of representative row, at most two variable slots plus the option of none, and at most 2^t choices in a variable slot. The row entropy is at most t+log₂(6d). Each edge's orientation is read by exactly two rows. The entropy chain rule applied in one fixed edge order bounds twice the full entropy by the sum of the row entropies: the conditional entropy of an edge in a row, given earlier edges of that row, is at least the entropy given all earlier edges of the graph. This gives the stated upper count. It is an exact quadratic coefficient, not just a description of one family.

## Two quantitative consequences

* **Closeness at equality.** If H is d-regular, an extremal blow-up can be made into a uniform copy of some optimal host orientation by reversing at most a 1/d fraction of its edges. To see this, choose a random transversal for the uniform copy. For one host edge, compare two independent random pairs of clones by replacing the endpoints one at a time. Its disagreement probability is at most the sum of the two one-end disagreement probabilities. At each fixed clone, only one neighboring slot is variable and its disagreement probability for two independent choices is at most 1/2. Summing over the v host vertices gives expected disagreement at most (v/2)t², against e t²=dv t²/2 edges. The matching construction shows that uniformity itself cannot be forced: if all arbitrary matched matrices are balanced (take t even), every uniform-copy orientation disagrees on at least (v/4)t² edges, a 1/(2d) fraction.
* **Near equality.** Write Δ=(f−v/2)−C/t³ for the scaled cyclic-face deficit of an orientation with C cyclic lifted faces. Fix a clone x and say a slot is η-variable if each direction occurs to at least an η fraction of that neighboring fiber. If two slots are η-variable, conditioning on all other choices gives a binary square. At least one of its four corners has at least three defects, and it occurs with probability at least η². Thus the conditional expected excess defects are at least 2η². Summed over host sites, the fractions of clones with two η-variable slots total at most Δ/η², since the sum of expected excess defects is 2Δ.

This is a fixed-host, orientation-sensitive refinement adjacent to [Erdős #600](https://www.erdosproblems.com/600), not a solution of its undirected extremal problem. The mod-seven blow-up still has book size exactly 2t in the underlying graph, independent of orientation. The distinction is that the local odd-link bound and the number of freely variable comparison blocks now have a precise joint answer for this family.

## Exact controls

The following reproduces the mod-seven orientation from the published face signs, finds its twelve matched edges, verifies a nonuniform three-clone lift, and checks the one-row assertion at small odd lengths. The proofs above are for all lengths and all t.

```js

const check=(x,m)=>{if(!x)throw Error(m);};
const def=a=>a.reduce((s,x,i)=>s+(x===a[(i+1)%a.length]?1:0),0);
for(let d=3;d<=35;d+=2)for(let e=0;e<d;e++)for(const start of [0,1]){
 const a=Array(d);a[e]=start;
 for(let j=1;j<d;j++)a[(e+j)%d]=j%2===1?start:1-a[(e+j-1)%d];
 check(def(a)===1,"one wedge");
 const ok=[];
 for(let i=0;i<d;i++){const b=a.slice();b[i]^=1;if(def(b)===1)ok.push(i);}
 check(ok.length===2&&ok.includes(e)&&ok.includes((e+1)%d),"only endpoints vary");
 const b=a.slice();for(const i of ok)b[i]^=1;check(def(b)===3,"no independent second slot");
}
const p=7,S="12021212021112120121220112211211020201100122010122122120",
      mod=x=>(x%p+p)%p,V=[];
for(let a=0;a<p;a++)for(let b=0;b<p;b++)
 if(a*p+b>0&&a*p+b<mod(-a)*p+mod(-b))V.push([a,b]);
const is=(i,j)=>{const [a,b]=V[i],[c,d]=V[j];return [1,p-1].includes(mod(a*d-b*c));};
const K=(i,j)=>i<j?i*V.length+j:j*V.length+i;
const T=[],inc=new Map();
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(is(i,j))
for(let k=j+1;k<V.length;k++)if(is(i,k)&&is(j,k)){
 const q=T.push([i,j,k])-1;
 for(const [a,b] of [[i,j],[j,k],[k,i]]){
  let f=K(a,b);if(!inc.has(f))inc.set(f,[]);
  inc.get(f).push([q,a<b?1:-1]);
 }
}
const nei=T.map(()=>[]);
for(const ab of inc.values()){check(ab.length===2,"book cap");const [[i,a],[j,b]]=ab;
 nei[i].push([j,-a*b]);nei[j].push([i,-a*b]);}
const ref=Array(T.length).fill(0);ref[0]=1;const queue=[0];
for(const i of queue)for(const [j,z] of nei[i]){if(!ref[j]){ref[j]=z*ref[i];queue.push(j);}else check(ref[j]===z*ref[i],"surface orientation");}
check(queue.length===T.length&&T.length===56,"faces");
const E=new Map([...inc.keys()].map(k=>[k,0]));
for(let i=0;i<T.length;i++)if(S[i]!=="0"){
 const [a,b,c]=T[i],sg=(S[i]==="1"?1:-1)*ref[i];
 for(const [u,v] of [[a,b],[b,c],[c,a]]){const k=K(u,v),d=sg*(u<v?1:-1);
  check(!E.get(k)||E.get(k)===d,"face prescription");E.set(k,d);}
}
for(const [k,v] of E)if(!v)E.set(k,1);
const orient=(u,v)=>(u<v?1:-1)*E.get(K(u,v));
const cyclic=(a,b,c)=>a===b&&b===c;
let matching=new Set(),seen=new Set(),f=0;
for(const [a,b,c] of T){const ab=orient(a,b),bc=orient(b,c),ca=orient(c,a);
 if(cyclic(ab,bc,ca)){f++;continue;}
 const d=[a,b,c].filter(u=>{const v=[a,b,c].filter(v=>u!==v);return orient(u,v[0])===orient(u,v[1]);});
 check(d.length===2&&d.every(x=>!seen.has(x)),"matching endpoints");
 d.forEach(x=>seen.add(x));matching.add(K(...d));
}
check(f===44&&matching.size===12&&seen.size===24,"Farey optimum");
const t=3;let lifted=0;
function bit(u,i,v,j){const k=K(u,v);return orient(u,v)*(matching.has(k)&&((i*j+i+j+k)%2)?-1:1);}
for(const [a,b,c] of T)for(let i=0;i<t;i++)for(let j=0;j<t;j++)for(let k=0;k<t;k++)
 if(cyclic(bit(a,i,b,j),bit(b,j,c,k),bit(c,k,a,i)))lifted++;
check(lifted===44*t**3,"nonuniform lift");
console.log([V.length,inc.size,T.length,f,matching.size,lifted]);
```
