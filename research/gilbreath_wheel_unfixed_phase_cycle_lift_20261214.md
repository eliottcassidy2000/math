# Unknown internal wheel phases need only one residue per prefix state

This removes the fixed residue chart in the [crossing-span inverse](https://github.com/eliottcassidy2000/math/blob/b11dcc4fd75cdeb19afdb33848961752f63fab3c/research/gilbreath_overlapping_wheel_spans_cycle_inverse_20261214.md) for the class of crossing **difference bounds**. It does not handle a general additional signed sum with mixed coefficients, nor does it require the quotient to be a tree, the allowed residue sets to be connected, or the crossing endpoints to be fixed.

Let X_i be the prefix perturbation, X_0=0. At each prefix vertex i, give an arbitrary set A_i of allowed residues mod W, with A_0={0}; an empty set makes the problem impossible. For any fixed shared omission class, this is the wheel test on the translated prime labels. All physical restrictions now have the form

    X_v >= X_u + c - W*s*q,   s in {0,1},

at radius k=Wq+a, with 0≤a<W fixed. The upper/lower radius bounds give opposite edges of intercept −a and slope coefficient s=1; positive half-gaps and crossing span bounds give fixed edges. An individual marked gap quota is also an edge. The physical margin edges make adjacent vertices mutually reachable.

**Lift each prefix vertex to its allowed residues.** From state (u,r), an edge sends an incoming value x≡r to the *least* integer in the target domain congruent to some member of A_v that is at least x+c−Ws q. This is x+c−Ws q+e, where e∈[0,W−1] is the smallest rounding adjustment giving an allowed target residue. Crucially the target residue and adjustment do not depend on q. On the quotient coordinate of x, the edge has weight B−s q for the appropriate integer B.

Retain states reachable from (0,0). Every retained state can return to this anchor by following the physical adjacent path back, because its last step has only one possible residue. A positive reachable cycle can be iterated and returned to the anchor to exceed zero, so prevents feasibility. Conversely, if all reachable cycles have nonpositive weight, take the largest actual lower bound propagated to each prefix, across all paths and all its allowed end residues. Each such maximum exists: in the lifted graph deleting nonpositive cycles cannot lower a walk weight at its fixed end state. The anchor maximum is zero. The value selected at a prefix is from an allowed residue. Extending one walk which attains that maximum by each outgoing edge shows that the selected values satisfy every lower bound. This is also the componentwise *least* feasible solution, since each propagated value is necessary for every solution by induction. Negating all prefix variables and residue sets gives the greatest solution. Consequently any statistic monotone in all the prefix variables (in particular one linear target with coefficients all of one sign) can be maximized by one of those two vectors.

For the difference-bound-only radius inverse take the maximum of zero and ceil(B_C/S_C) over reachable cycles with S_C>0. Cycles with S_C=0, B_C>0 give impossibility at every radius. At most nW states are needed, rather than W^n words; n counts prefixes. The exact dynamic program tracks maximal intercept for each path length and number of radius edges through paths of length at most nW. Equivalently take a standard real difference-constraint LP on the reachable lifted graph with q as the objective and ceil its minimum. Then optimize the remainder within the first block; feasibility is monotone in actual radius. If the missed class is not specified, enumerate one shared class modulo W and take the minimum (at most W choices, not one class per span). The complexity is polynomial in the numerical wheel and number of inequalities, not in the radius or the product of local phase choices.

**Scope difference.** The previous fixed-chart common-rounding proof can handle one arbitrary signed linear score. The new no-chart route only guarantees difference-bound constraints during symbolic inversion. At fixed radius its extremal vectors do cover sign-consistent prefix objectives; a general mixed-sign objective cannot be read from the componentwise extrema. Wheel feasibility is still not prime realization.

Exact replays: 3,072 arbitrary-residue crossing systems compared with direct enumeration, plus 768 symbolic cutoffs compared with independent fixed-radius relaxation. The latter comparison probes a large radius for reported infeasibility; the all-radius impossibility statement comes from the zero-slope cycle proof, not from that check.

```js
const mod=(x,W)=>(x%W+W)%W;
function graph(d,A,W,sp,a){
 const n=d.length+1,A0=A.map((v,i)=>i?v:[0]), ids=[], states=[];
 for(let i=0;i<n;i++){ids[i]=new Map;for(const r of A0[i]){ids[i].set(r,states.length);states.push([i,r]);}}
 if(A0.some(x=>!x.length))return null;
 const E=[];
 for(let j=1;j<n;j++) E.push([j-1,j,-a,1],[j,j-1,-a,1],[j-1,j,1-d[j-1],0]);
 for(const [i,j,L,U] of sp){if(L>-Infinity)E.push([i,j,L,0]);if(U<Infinity)E.push([j,i,-U,0]);}
 const F=states.map(()=>[]);
 for(const [i,j,c,s] of E)for(const r of A0[i]){
  const b=Math.min(...A0[j].map(t=>mod(t-r-c,W))),t=mod(r+c+b,W);
  F[ids[i].get(r)].push([ids[j].get(t),(r+c+b-t)/W,s]);
 }
 const seen=new Set([0]),Q=[0];
 for(const v of Q)for(const [u] of F[v])if(!seen.has(u)){seen.add(u);Q.push(u);}
 const idx=new Map(Q.map((v,i)=>[v,i]));
 return Q.map(v=>F[v].map(([u,c,s])=>[idx.get(u),c,s]));
}
function feasible(F,q){
 if(!F)return false;
 const n=F.length,D=F.map(()=>-Infinity);D[0]=0;
 for(let k=0;k<n;k++){
  let changed=false;
  for(let v=0;v<n;v++)for(const [u,c,s] of F[v])if(D[v]+c-s*q>D[u]){
   D[u]=D[v]+c-s*q;changed=true;if(u===0&&D[u]>0)return false;
  }
  if(!changed)return true;
 }
 return false;
}
function brute(d,A,W,sp,k){
 const P=[0];
 function rec(j){
  if(j===d.length)return true;
  for(let x=Math.max(-k,1-d[j]);x<=k;x++){
   P[j+1]=P[j]+x;
   if(A[j+1].includes(mod(P[j+1],W))&&sp.every(([i,l,L,U])=>l!==j+1||(L<=P[l]-P[i]&&P[l]-P[i]<=U))&&rec(j+1))return true;
  }return false;
 }return rec(0);
}
let seed=17;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
for(let z=0;z<3072;z++){
 let W=2+R(5), n=2+R(4),d=Array.from({length:n},()=>1+R(16)),a=R(W),q=R(3),k=W*q+a;
 let A=[[0],...d.map(()=>Array.from({length:W},(_,i)=>i).filter(()=>R(4)))],sp=[];
 for(let t=0;t<4;t++){let i=R(n),j=i+1+R(n-i),L=R(25)-12;sp.push([i,j,L,L+R(8)]);}
 if(feasible(graph(d,A,W,sp,a),q)!==brute(d,A,W,sp,k))throw Error(JSON.stringify({W,d,A,sp,a,q}));
}
console.log(3072);

function firstSector(n,E){
  let q=0;
  for(let v=0;v<n;v++){
    let D=Array.from({length:n},()=>Array(n+1).fill(Infinity));D[v][0]=0;
    for(let len=1;len<=n;len++){
      let F=Array.from({length:n},()=>Array(n+1).fill(Infinity));
      for(const [a,b,c,s] of E)for(let j=0;j<=len-s;j++)
        F[b][j+s]=Math.min(F[b][j+s],D[a][j]+c);
      D=F;
      for(let j=0;j<=len;j++)if(D[v][j]<0){
        if(j===0)return Infinity;
        q=Math.max(q,Math.ceil(-D[v][j]/j));
      }
    }
  }
  return q;
}

function firstUnknown(F){
 if(!F)return Infinity;
 const E=F.flatMap((a,v)=>a.map(([u,c,s])=>[v,u,-c,s]));
 return firstSector(F.length,E);
}
let checks=0;
for(let j=0;j<768;j++){
 const W=2+R(4), n=2+R(3), a=R(W), d=Array.from({length:n},()=>1+R(12));
 const A=[[0],...d.map(()=>Array.from({length:W},(_,i)=>i).filter(()=>R(3)))];
 const sp=[[0,n,R(18)-9,R(12)+1],[1,n,R(16)-8,R(12)+1]];
 const F=graph(d,A,W,sp,a), q=firstUnknown(F);
 if(q<Infinity?(!feasible(F,q)||(q>0&&feasible(F,q-1))):feasible(F,100000))throw Error("symbolic cutoff");
 checks++;
}
console.log(checks);
```
