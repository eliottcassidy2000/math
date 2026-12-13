# A cut tree prices shared Catalan residue defects on bipartite shores

[The shared-width deletion theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/68e10eb507ad95761d76a378fbdee71553dd7291/abstract-concepts/catalan-fibre-mass-residue-minimum-frustration.md) counts which charts must miss their local optimum at fixed mass. Give each chart a nonnegative price for being non-tight. On a bipartite shore graph this weighted problem is solved by a single cut tree whenever only one prime power remains active. This prices chart failure marks, **not** actual total edge losses and not unrestricted Erdős #600.

## Reduction

Let p=2k+1 denote the odd Catalan modulus (not necessarily prime), W the normalized total width, and fix the global bipartition of the shore graph H. Give vertices signed charge +1 on the left, −1 on the right. Under the same large-mass and central-chamber assumptions as the deletion theorem, D is sufficient iff gcd(p, χ(C) for components C of H−D) divides W. Multiplying cardinalities by nonnegative costs does not change this equivalence between permitted deletions and achievable non-tight marks. For each prime ℓ with v_ℓ(W)<v_ℓ(p), put Q_ℓ=ℓ^(v_ℓ(W)+1). Sufficiency is equivalent to: for each active ℓ, some component has charge nonzero modulo Q_ℓ.

For one active ℓ with threshold Q, define λ_Q=min price(δ_H S) over vertex sets S with χ(S)≠0 modulo Q. The whole graph is an allowed side, with cost zero. Every adequate deletion includes the boundary of a charged component. Conversely delete δ_H S of a qualifying side; at least one remaining component inside S has nonzero charge modulo Q, since their charges sum to χ(S). Thus λ_Q is the exact answer. With no active prime, the answer is zero.

## Why a single tree suffices

If total charge is nonzero modulo Q the answer is already zero. Otherwise root a [Gomory–Hu cut tree](https://pages.stern.nyu.edu/~rgomory/academic_papers/11_flows.pdf). Annotate each parent edge by the charge of its child-side tree component. This is a conserved flow modulo Q: the charge of any set S is the signed sum of these annotations on the tree edges crossing S, since internal flows cancel and the total charge at the root closes. So if S has nonzero charge, at least one crossing edge of the tree has nonzero annotation. Its tree cut cost is the minimum cost of separating its endpoints in H, hence at most the cost of δ_H S. Conversely its fundamental cut has the annotation and is an allowed cut. The minimum weight of an annotated nonzero tree edge is therefore λ_Q. One tree and one subtree-sum pass suffice after prices are specified, even when Q is a higher prime power rather than prime.

For several active primes the same tree supplies all λ_Q. The optimum is bounded by **max λ_Q** and **sum λ_Q**. The upper bound follows by deleting the union of the chosen minimum cut boundaries: subdividing a nonzero-charge side cannot make all its resulting component charges zero. The maximum lower bound can be strict. At modulus 15 and W=1, use two disconnected double stars. In the first, join two opposite shore centers of stars with four leaves each; in the second use six leaves each. Their two center bridges cost one, and all leaf edges cost three. Cutting one bridge yields component imbalances ±3 or ±5, passing only one of the prime obstructions. Cutting both bridges costs two and works, although each separate λ is one. In general the bounds do not assert that one cut or a union of fundamental tree cuts is optimal.

## Replay

Compare every adequate deletion, every charged cut, and the best annotated fundamental cut for 1,776 weighted bipartite graphs (through five labelled vertices and edge prices zero, one or two), in 8,880 single-active-prime cases. The replay searches tiny labelled trees to verify the cut property directly; the general algorithm uses a standard Gomory–Hu construction, not enumeration.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function cap(edges,s){let w=0;for(const [i,j,c] of edges)if(((s>>i)^(s>>j))&1)w+=c;return w;}
function imbalances(n,nl,edges,del){
 const seen=Array(n).fill(false),out=[];
 for(let i=0;i<n;i++)if(!seen[i]){
  let q=[i],a=0;seen[i]=true;
  for(let k=0;k<q.length;k++){
   const x=q[k];a+=x<nl?1:-1;
   edges.forEach(([v,w],j)=>{if((del>>j)&1)return;const y=x===v?w:x===w?v:-1;if(y>=0&&!seen[y]){seen[y]=true;q.push(y);}});
  }
  out.push(a);
 }return out;
}
function cuts(n,nl,E,Q){
 const A=(1<<n)-1;let z=Infinity;
 for(let s=1;s<A;s++){
  let q=0;for(let j=0;j<n;j++)if((s>>j)&1)q+=j<nl?1:-1;
  if(q%Q)z=Math.min(z,cap(E,s));
 }
 if((2*nl-n)%Q)z=0;
 return z;
}
function trees(n){
 const a=[];
 for(let c=0;c<n**(n-2);c++){
  let x=c,w=[],d=Array(n).fill(1),e=[];
  for(let j=0;j<n-2;j++){const r=x%n;x=Math.floor(x/n);w.push(r);d[r]++}
  for(const r of w){const i=d.indexOf(1);e.push([i,r]);d[i]--;d[r]--}
  e.push(d.flatMap((v,i)=>v===1?[i]:[]));a.push(e);
 }return a;
}
function cutTree(n,E){
 const full=(1<<n)-1,values=Array.from({length:n},()=>Array(n).fill(Infinity));
 for(let s=1;s<full;s++){
  const c=cap(E,s);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(((s>>i)^(s>>j))&1)values[i][j]=Math.min(values[i][j],c);
 }
 for(const T of trees(n)){
  const out=[];
  for(let e=0;e<T.length;e++){
   const [u,v]=T[e];let set=1<<u,ch=true;
   while(ch){ch=false;for(let j=0;j<T.length;j++)if(j!==e){
    const [x,y]=T[j];if(((set>>x)^(set>>y))&1){set|=(1<<x)|(1<<y);ch=true;}
   }}
   const c=cap(E,set);
   if(c!==values[Math.min(u,v)][Math.max(u,v)])break;
   out.push([set,c]);
  }
  if(out.length===T.length)return out;
 }
 throw Error('no cut tree');
}
let cases=0,cert=0;
for(let n=2;n<=5;n++)for(let nl=1;nl<n;nl++){
 const edges=[];for(let i=0;i<nl;i++)for(let j=nl;j<n;j++)edges.push([i,j]);
 for(let w=0;w<3**edges.length;w++){
  let x=w;const E=edges.map(([i,j])=>{let c=x%3;x=Math.floor(x/3);return [i,j,c]}).filter(e=>e[2]);
  const t=cutTree(n,E);
  for(const [p,k] of [[3,0],[9,0],[9,1],[15,0],[15,1]]){
   const W=p===15?(k===0?5:3):k===0?1:3,Q=p===15?(k===0?3:5):k===0?3:9;
   let z=Infinity;
   for(let d=0;d<1<<E.length;d++){
    const a=imbalances(n,nl,E,d).reduce(gcd,p);
    if(W%a===0)z=Math.min(z,E.reduce((s,e,j)=>s+(((d>>j)&1)?e[2]:0),0));
   }
   if(z!==cuts(n,nl,E,Q))throw Error([n,nl,w,p,k,z]);
   let tc=Infinity;
   for(const [s,c] of t){
    let h=0;for(let j=0;j<n;j++)if((s>>j)&1)h+=j<nl?1:-1;
    if(h%Q)tc=Math.min(tc,c);
   }
   if((2*nl-n)%Q)tc=0;
   if(tc!==z)throw Error([n,nl,w,p,k,tc,z]);
   cases++;
  }
  cert++;
 }
}
console.log({cases,cert});
```
