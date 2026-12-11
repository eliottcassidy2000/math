# All-depth carries force a Bose–Chowla endpoint repair cost of at least q/(2 exp(1))

This strengthens [Weil's one-sixth endpoint bound](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4). Inserting a missing off-line mark at or asymptotically near either ordinary endpoint costs at least **(1/(2 exp(1))-o(1))q** deletions, uniformly in the chart and its base. The constant is about 0.18394. We count all fixed depths of ordinary carry chains and use their parity, not just the number of sharing arcs. This is a lower bound for repairing one chart, not a determination of the exact repair cost in every chart or a proof of [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## Logarithms at every fixed carry depth

Keep the preceding note's involution C, degree-two map F and marked linear chart A, with F∘C=F. On the projective parameter line the three-point set Z={−γ,−barγ,∞} is fixed pointwise by F. In addition F sends C(Z) to Z. For example F(−γ)=−γ by the modular product identity, and the infinity assertions follow from the poles of F (the affine involution case has only infinity). Exclude the identity involution, already treated by the stronger incidence bound in the preceding note.

At fixed d consider the d+2 normalized logarithms at

    b, C(b), C(F(b)), ..., C(F^d(b)).

They are jointly equidistributed on the (d+2)-dimensional unit torus as q grows. The uniformity is over the chart, missing off-line mark, and base; d is fixed. Here is the additional valuation argument beyond the earlier three logs. For a Fourier mode, take the last nonzero coordinate, assuming it has positive iterate depth j. In the nonexceptional case choose a point with F^j(b)=C(−γ). This target is outside Z. Earlier zeros or poles of a C∘F^i chart would put F^i(b) in C(Z), hence F^(i+1)(b) in the fixed set Z. Earlier zeros or poles of the initial b-chart would also put the iterate in Z. No such point can be the nominated preimage. That preimage thus detects the last Fourier coefficient alone through a zero of C(F^j(b))+γ. In the exceptional nonidentity case, instead choose F^j(b)=C(∞), again outside Z. It detects the last coefficient through a pole and is unshared by the same argument. For a mode supported in the first two charts, use the two-chart valuation test in Weil's note.

All ramification multiplicities and degrees in this argument are bounded for fixed d. In the split [Katz Lang-character model](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf), the last detected nonzero valuation is an integer of bounded magnitude (a zero on the chosen branch), or a bounded nonzero multiple of q+1 (a pole). It is not divisible by q²−1 for sufficiently large q. The rank-one sheaf is therefore geometrically nontrivial, and [Deligne's bound](https://www.numdam.org/item/PMIHES_1980__52__137_0/) gives fixed-mode O_d(sqrt(q)) cancellation (the constant can also depend on the fixed mode), uniformly in the chart. The bounded-conductor and finite-grid argument from the preceding note gives the assertion. F is surjective over the algebraic closure as a nonconstant rational map, so the specified preimages exist. Rational points at invalid charts and fixed C-inputs affect only O_d(1) terms.

## Sinks certify a stronger deletion bill

Direct arcs in the collision graph from a collision to the collision that uses its output as input, if that next collision is ordinary. Each vertex has at most one outgoing arc. Define P_d as the number of directed walks of length d in this graph; P_0 counts all ordinary collisions. For r/N->0, a d-walk requires d+1 successive ordinary carries. In the torus limit their successive sums are increasing, so the condition is that the sum of all d+2 logged inputs is at most one. Away from the limiting endpoint the strict affine strip inequalities have the same limiting volume by dominated convergence; their boundaries have measure zero. The ordinary volume is 1/(d+2)!, and initial input order counts each collision twice. Thus

    P_d = q/[2(d+2)!] + o_d(q).

Right endpoints give the same argument after reflecting the ordinary representatives x->N-1-x, which is another valid Bose chart with inverse primitive base and rescaled lambda. The identity-involution characteristic-two case has deletion lower bound q/4-o(q) already.

For an outdegree-at-most-one directed graph, P_d-P_(d+1) counts vertices whose unique walk stops exactly at depth d, with cyclic components contributing zero. In components terminating at a sink, vertices of odd distance to the sink cover every edge. Hence the maximum matching has size at most the number of odd-distance vertices in each such component. The number of vertices less the matching size is at least the number of even-distance vertices. Other components can only contribute nonnegatively to this bill. The deletion/matching equivalence from Weil's note therefore gives, for any fixed J,

    required deletions >= sum_(j=0)^J (P_(2j)-P_(2j+1)).

Take q to infinity first, then J to infinity; this step needs no uniform estimate for growing depth. The series is (q/2) sum_(k>=2) (-1)^k/k! in its leading normalized constant, namely q/(2 exp(1)). For example J=1 alone yields 11q/60-o(q).

## Finite replay

The replay adapts the original finite chart enumerator, counts the first eight walk lengths, and checks the parity count directly. At the exact left endpoint the chart has no old mark zero; the output log strictly increases along directed arcs. Thus there are no cycles and the replay also computes the exact matching by a two-state tree recursion. For q=1009 with w=1, the walk counts are (242,79,20,4,0,...), the parity lower bound is 179, and the exact bill for these ordinary collisions is 181.

```js
function audit(p){
 const mod=(x,m=p)=>(x%m+m)%m,N=p*p-1;
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let nu=2;while(sq.has(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(x,e)=>{let z=[1,0];for(e=mod(e,N);e;e=Math.floor(e/2),x=mul(x,x))if(e%2)z=mul(z,x);return z};
 let h;
 outer:for(let b=1;b<p;b++) { candidate:for(let a=0;a<p;a++){
  let z=[1,0],log=new Int32Array(p*p).fill(-1);
  for(let j=0;j<N;j++){let key=z[0]+p*z[1];if(log[key]>=0)continue candidate;log[key]=j;z=mul(z,[a,b]);}
  h=[a,b,log];break outer;
 }}
 const [ha,hb,log]=h,rows=[];
 for(const [u,v] of [[1,0],[1,2],[0,2]])for(const r of [0,Math.floor(N/2),N-1]){
  const lam=mul(pow([ha,hb],r),pow([u,v],N-1));
  const A=Array.from({length:p},(_,i)=>{const [x,y]=mul(lam,[i,1]);return log[x+p*y]});
  const idx=new Map(A.map((x,i)=>[x,i]));if(idx.has(r))throw Error("present");
  const input=new Int32Array(p).fill(-1), outputs=[], direct=new Set();
  for(let b=0;b<p;b++)for(let c=b;c<p;c++){
    const a=idx.get(mod(A[b]+A[c]-r,N));if(a===undefined)continue;
    const ord=A[b]+A[c]===r+A[a];
    if(!ord)continue;
    if(input[b]>=0||input[c]>=0||a===b||a===c)throw Error("incidence");
    input[b]=input[c]=outputs.length;
    outputs.push(a);direct.add([a,b,c].sort((i,j)=>i-j).join(","));
  }
  if(direct.size!==outputs.length)throw Error("duplicate");
  const E=outputs.filter(a=>input[a]>=0).length;
  const s=r/N,H=p/2*(.5+s-s*s);
  const I=Array.from({length:5000},(_,i)=>s+(i+.5)/5000)
    .reduce((sum,t)=>sum+(1-Math.abs(t-1))*(1-Math.abs(t-2*s)),0)/5000;
  const next=outputs.map(a=>input[a]);let ps=[],nn=outputs.length,ev=0,vm=0;
    for(let j=0;j<8;j++){let c=0;for(let x=0;x<nn;x++){let t=x;for(let i=0;i<j&&t>=0;i++)t=next[t];if(t>=0)c++;}ps.push(c);}
    for(let x=0;x<nn;x++){let t=x,d=0;while(t>=0&&d<=nn){t=next[t];d++;}if(t<0&&(d-1)%2===0)ev++;}
    for(let j=0;j+1<ps.length;j+=2)vm+=ps[j]-ps[j+1];if(vm>ev)throw Error("depth");
    let nu=null;
    if(r===0){
     const kids=Array.from({length:nn},()=>[]);let visited=0;
     next.forEach((x,i)=>{if(x>=0)kids[x].push(i);});
     function tree(x){visited++;let base=0,bonus=0;
      for(const y of kids[x]){const [f,b]=tree(y);base+=f;bonus=Math.max(bonus,1+b-f);}
      return [base+bonus,base];
     }
     nu=0;for(let x=0;x<nn;x++)if(next[x]<0)nu+=tree(x)[0];
     if(visited!==nn||nn-nu<ev)throw Error("matching");
    }
    rows.push({p,u,v,r,ps,ev,vm,minimum:nu===null?null:nn-nu});
 }
 return rows;
}

const out=[53,101,211,401,1009].flatMap(audit);
const a=out.find(z=>z.p===1009&&z.u===1&&z.v===0&&z.r===0);
if(out.length!==45||String(a.ps)!=="242,79,20,4,0,0,0,0"||a.ev!==179||a.minimum!==181)
 throw Error("endpoint audit");
console.log(a);
```
