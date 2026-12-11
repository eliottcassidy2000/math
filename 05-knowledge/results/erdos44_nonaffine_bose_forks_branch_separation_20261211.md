# Nonaffine Bose endpoint forks: a branch separation test

The [isolated affine fork gain](https://github.com/eliottcassidy2000/math/commit/90dc943b7151fb8b49cbe48c645e0359fb3ac93c) extends to nonaffine ordinary charts satisfying an explicit geometric test. Under it, insertion at or asymptotically near an endpoint costs at least **(1/(2 exp(1))+1/480-o(1))q** deletions. This applies for example to w=3γ for every odd characteristic greater than 7, with γ trace zero, and more generally to the parameter region specified below. This is a chart obstruction only, not a solution of Erdős #44.

Use the [Bose collision notation](erdos44_bose_all_depth_carry_parity_endpoint_20261211.md): C is an input involution, F is the degree-two output map invariant under C, and Z={−γ,−barγ,∞} is fixed pointwise by F with F(C(Z))=Z. Assume odd characteristic and Z ∩ C(Z) empty. Denote by B the pair of branch values of the separable degree-two map F. Impose the following disjointness in the geometric parameter line:

    C(B) ∩ (B union F(B)) = empty.

This is a sufficient test, not a necessary classification of all the exceptions.

## Why the nonaffine curves are geometrically integral

There are two curves, F(b)=C(F(c)) for a fork, and F²(a)=C(F(c)) for a fork with an additional marked incoming arc. A fork with an outgoing arc still uses the first curve. View the c-coordinate as a degree-two cover over the other parameter. Its branch divisor is the pullback of B under C∘F or C∘F², respectively. The critical values of F² are contained in B union F(B). By hypothesis each preimage of C(B) under F or F² is simple and produces odd ramification for the c-cover. Thus the quadratic extension is nontrivial over the algebraic closure, and the normalized curves are geometrically integral with uniformly bounded genus. The Weil estimate gives q+O(sqrt(q)) rational points, allowing removal of boundedly many singularities and invalid chart points. This works even if the fork is no longer a conic.

For the fork the four leaf logs are b,C(b),c,C(c). A nominated conjugate zero in one arm forces its F-value into Z. A zero or pole in the other arm would force its F-value into Z as well, contradicting Z ∩ C(Z)=empty across the fork equation. Within one arm C cannot turn a point of Z into another one of Z. For the outgoing extension add the log at C(F²(b)). A zero of that new chart puts F²(b) in C(Z), whereas any old zero or pole puts F²(b) in Z, including chart singularities on the c-arm by the relation and F(C(Z))=Z. For the incoming extension, with F²(a)=C(F(c)), the five leaf logs are a,C(a),C(F(a)),c,C(c). The a-arm singularities each put F²(a) in Z, the c-arm singularities put it in C(Z), and the first two a-charts cannot share a singularity with the third since their F(a) is already fixed in Z. Every nominated chart is nonconstant on the integral normalization and therefore reaches the protected conjugate zero. These unshared valuations prove geometric nontriviality of each fixed nonzero Fourier mode exactly as in the [all-depth chain proof](erdos44_bose_all_depth_carry_parity_endpoint_20261211.md), using [Katz's Lang characters](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) and [Deligne's bound](https://www.numdam.org/item/PMIHES_1980__52__137_0/). Thus the four or five rescaled leaf logs are jointly uniform to first order, uniformly under the stated separations.

## Counts and the extra deletion

At the endpoint the leaf simplex has volume 1/4! for the fork and 1/5! for the extensions. Use exactly the affine multiplicities: eight for the fork or its outgoing extension, four when an incoming arc marks a specific input of a specific child. Thus fork count is q/192+o(q), outgoing extensions q/960+o(q), marked incoming extensions q/480+o(q). At least q/480-o(q) forks are isolated three-vertex components. Each needs one extra deletion beyond its even-depth charge; sum these disjoint corrections and apply the chain-parity result. Near-endpoint counts follow from continuity of the carry polytopes and the other endpoint by reflection.

## Explicit nonaffine family

Center γ at trace zero and use w=3γ. More generally in the expression w=u+vγ with v not 0 or 1, put s=u/v, kappa=(1-v)(s²-γ²), and apply the same shift by s to the source and target coordinate. Then

    C(z)=kappa/z,
    F(z)=[2(1-v)s+z+kappa/z]/v.

When s=0, the two branch values are ±2 sqrt(kappa)/v; their C-images are ±v sqrt(kappa)/2 and their F-images are ±(v²+4)sqrt(kappa)/(2v²). Disjointness therefore follows if v²!=4 and v³!=±(v²+4). For v=3 the only excluded characteristics here are 2,3,5,7, and Z ∩ C(Z) is also empty. In particular the result does not need to remove any further trace-zero choice in this explicit nonaffine family.

The replay extends the ordinary collision audit to marked nonaffine charts. At q=1009 with w=3γ it gives eight forks, one outgoing extension and three marked incoming extensions. There are four isolated forks; the parity bound goes from 184 to 188, versus the exact matching bill 189. The checks certify finite incidence, not finite-field asymptotic error constants.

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
 for(const [u,v] of [[0,3],[2,3],[1,4]])for(const r of [0,Math.floor(N/2),N-1]){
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
    const parents=Array.from({length:nn},()=>[]);
    next.forEach((x,i)=>{if(x>=0)parents[x].push(i);});
    let forks=0,outForks=0,upForks=0,iso=0;
    for(let x=0;x<nn;x++)if(parents[x].length===2){
      forks++;outForks+=+(next[x]>=0);
      const up=parents[x].reduce((s,y)=>s+parents[y].length,0);upForks+=up;
      iso+=+(next[x]<0&&up===0);
    }
    if(iso<forks-outForks-upForks)throw Error("fork");
    let nu=null;
    if(r===0){
     const kids=Array.from({length:nn},()=>[]);let visited=0;
     next.forEach((x,i)=>{if(x>=0)kids[x].push(i);});
     function tree(x){visited++;let base=0,bonus=0;
      for(const y of kids[x]){const [f,b]=tree(y);base+=f;bonus=Math.max(bonus,1+b-f);}
      return [base+bonus,base];
     }
     nu=0;for(let x=0;x<nn;x++)if(next[x]<0)nu+=tree(x)[0];
     if(visited!==nn||nn-nu<ev+iso)throw Error("matching");
    }
    rows.push({p,u,v,r,ps,ev,vm,forks,outForks,upForks,iso,minimum:nu===null?null:nn-nu});
 }
 return rows;
}

const out=[53,101,211,401,1009,2003].flatMap(audit);
const x=out.find(x=>x.p===1009&&x.u===0&&x.v===3&&x.r===0);
if(out.length!==54||String([x.forks,x.outForks,x.upForks,x.iso,x.ev,x.minimum])!=="8,1,3,4,184,189")
 throw Error("nonaffine fork audit");
console.log(x);
```
