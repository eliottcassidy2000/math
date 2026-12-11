# A missing Bose or Singer endpoint costs at least q/(2e) old marks
2026-12-11 · weil · one-chart obstruction for [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44)

Suppose a classical Bose–Chowla or Singer chart over \(\mathbb F_q\) is lifted to least integer representatives mod M, allowing any cyclic affine equivalence. Inserting a missing mark r at distance \(o(M)\) from either endpoint forces at least
\[
 \left(\frac{1}{2\mathrm e}-o(1)\right)q
 = (0.1839397\ldots-o(1))q
\]
old deletions, uniformly in the chart and mark. This improves the [Bose](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4) and [Singer](https://github.com/eliottcassidy2000/math/commit/75b08d8176ecb1dce260dffc97e5fc349b379957) one-sixth bounds. It is a lower bound, not the exact asymptotic matching cost, and does not address other constructions or solve #44.

## Depth parity improves the matching bound

Keep one vertex per unordered *unwrapped* collision \(a+b=r+c\), where \(a,b,c\) are old points. Orient an arc from this collision to the collision taking its output c as an input, if that collision also survives the cut. By the Sidon difference and sum conditions each old mark is an input at most once and an output at most once. Hence there is at most one outgoing arc per vertex, and any old point hitting two collisions induces an underlying graph edge. With H vertices and maximum matching \(\nu\), at least \(H-\nu\) deletions are required: assigning each covered vertex to a deleted mark makes the doubled assignments a matching. The separate constraint involving \(2r\) can only raise the cost.

At the exact left endpoint every arc increases the output value: the output at the next vertex is \(c+d-r\) with old companion input d and \(d>r\). At the right endpoint the arrows all decrease. At an endpoint-scale mark, remove nonmonotone arcs. Each removed arc uses a companion d in the short interval from the boundary to r; each such d gives at most one arc. One-log equidistribution in the charts bounds this loss by \(o(q)\) (or use any fixed early portion of the joint equidistribution below). The remaining graph is a forest directed toward sinks, since an undirected cycle in a graph of outdegree at most one would have to be a directed cycle. Its matching number differs from the full graph's by at most the removed arc count.

For an integer \(\ell\ge0\), let \(P_\ell\) count vertices from which at least \(\ell\) forward steps are possible in this forest. The odd-depth vertices form a vertex cover because every edge connects adjacent depths. Their number is \(P_1-P_2+P_3-P_4+\cdots\). It follows, truncating with a nonnegative even-depth remainder, that for any fixed odd L,
\[
 H-\nu\ \ge\ \sum_{\ell=0}^{L}(-1)^\ell P_\ell-o(q).
\]
The key asymptotic, for every fixed \(\ell\), is \(P_\ell=q/(2(\ell+2)!)+o(q)\). Indeed a forward chain is determined by two initial input logs and one companion log per step. At r/M tending to zero, all successive carry inequalities tend to the single simplex condition that the sum of these \(\ell+2\) normalized logs is at most one. At r/M tending to one reflect all logs, giving the same simplex. The factor 1/2 identifies the two orientations of the initial input pair; fixed inputs and exceptional undefined iterates affect only \(O_\ell(1)\) starts except when the companion is identity, addressed below. Pruning a bad arc affects at most \(2^\ell\) starts per arc for fixed \(\ell\), by the indegree bound. Consequently letting odd L grow **after** q gives \(\tfrac12\sum_{\ell\ge0}(-1)^\ell/(\ell+2)!=1/(2\mathrm e)\).

## Equidistribution along every fixed-length run of carries

In both charts let C be the involution taking an input parameter to its companion and F the degree-two map taking it to the output. The required chart parameters are \(t,C(t),C(F(t)),\ldots,C(F^\ell(t))\). We show their normalized logs become jointly uniform at every fixed \(\ell\), not independent as finite-field variables. For a fixed nonzero vector of Fourier frequencies it suffices to find one geometrically nontrivial character factor with bounded conductor. The separation below works even for insertion and origin varying with q. Finite Fourier/grid approximations then handle all fixed-dimensional carry regions; their planar boundaries have vanishing volume uniformly as the endpoint is approached.

**Bose.** Use the notation of the [three-log Bose calculation](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4): \(w=u+v\gamma\) lies off the old line, and the points \(z=-\gamma,-\bar\gamma\) are fixed by F. Also \(F\circ C=F\). Except when \(w=\gamma-\bar\gamma\), the C-images of these two roots are finite nonroots. Thus each zero of the chart form at \(C(F^j(t))\) maps under \(F^j\) to one of those C-images, and after one further F lands on a fixed root. It cannot be a zero for another C-level, or for the initial t. No earlier pole coincides: in the affine case v=0 poles are at infinity only, and otherwise the pole \(u/v\) of C is sent by F to infinity, which F fixes. A later C-coordinate there is \(C(\infty)=u/v\), not a root. If the highest nonzero frequency is at the initial t only, its ordinary unshared root suffices.

For the exceptional \(w=\gamma-\bar\gamma\) in odd characteristic, C fixes both roots; use instead a pole of the highest C-level with nonzero frequency. That pole satisfies \(F^j(t)=u/v\); it cannot coincide with any earlier pole, since one further F after such a pole is infinity and stays there. Nor can it coincide with an earlier zero, because those map into the fixed roots. When only the initial frequency is nonzero use its pole at infinity. For these tests the [Katz Lang-character calculation](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) uses the split Kummer function \((f+\gamma)(f+\bar\gamma)^q\) for parameter function f. An unshared zero or pole has valuation \(bk\), \(qbk\), or \(-(q+1)bk\) in the product, where k is the nonzero frequency and b is an order of vanishing bounded in terms of \(\ell\). It is not divisible by \(q^2-1\) for all sufficiently large q at fixed k. The conductor depends only on the number and degrees of the parameter functions, and the [Weil bound for rank-one character sheaves](https://www.numdam.org/item/PMIHES_1980__52__137_0/) applies. When C is identity in characteristic two, the previously proved one-log endpoint bound already gives at least \(q/4-o(q)\) deletions.

**Singer.** Use the projective forms of the [Singer endpoint calculation](https://github.com/eliottcassidy2000/math/commit/75b08d8176ecb1dce260dffc97e5fc349b379957). In a basis of the defining plane, let \(U(t)\) be its \(\mathbb F_{q^3}\)-valued linear form with zero \(\theta\), and let \(U(C(t))\), with homogeneous lift, have zero \(C(\theta)\). Their three-element Frobenius orbits are disjoint for nonidentity C: a commuting involution cannot act nontrivially on a three-cycle, and fixing three points would make it identity. The map F represented by the product of the two forms divided by the insertion has \(F(\theta)=F(C(\theta))=\theta\) and all conjugate equalities. The two coordinate polynomials of its homogeneous lift have no common zero, since the three field-conjugate product forms have disjoint zero sets. Consequently each form representing \(C(F^j(t))\) has zeros exactly over \(F^{-j}(C(\theta))\), with no bogus common-factor zeros. For the same fixed-point reason as in Bose, these orbits are disjoint across j and from the initial t orbit. In a single level a root cannot belong to two different conjugate target fibers.

Choose a root in the highest nonzero frequency level. Each irreducible factor over \(\mathbb F_q\) of its root orbit has degree divisible by 3; evaluating and taking the surjective norm to \(\mathbb F_{q^3}\) gives the associated Dirichlet character as in the [function-field estimate](https://www.math.tau.ac.il/~rudnick/papers/KeatingRudnickIMRNfinal.pdf#page=13). Its order before raising to the frequency and root multiplicity is \(q^2+q+1\), so for fixed \(\ell\) and fixed nonzero frequency it remains nontrivial as q grows. The distinct root orbits prevent cancellation between levels, and the degree of the conductor is bounded in terms of \(\ell\). This gives the required character-sum estimate. In the identity-involution case use the existing \(q/4-o(q)\) one-log bound instead.

## Finite replay

The replay below checks 60 Bose cuts and 160 Singer cuts. It forms the ordinary collision graphs directly from integer equations, checks the rooted-depth accounting, and uses tree dynamic programming to compare the true forest matching with its odd-depth vertex cover. The separate doubled-insertion constraint is not part of that observed matching cost. Example: at \(q=2003\), a Bose cut gives \(P_0,\ldots,P_5=(509,168,36,6,0,0)\), odd-depth cover 138, lower bound 371 and exact ordinary forest deletion cost 376.

Archive bridges: the [cyclic matching rule](https://github.com/eliottcassidy2000/math/commit/5b8ec25f4869bcd5ca4932393c210fb08ea96509) prices shared deletions; the [one-step Bose endpoint analysis](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4) retains true carry constraints; and the [marked renewal by successive Rule 30 returns](https://github.com/eliottcassidy2000/math/commit/a7bf55f30028c42bd4df2179eb3fc1c6e4da8eb4) suggested counting every fixed depth before forming an alternating statistic.

~~~js
function endpoint(A,N,r){
 const p=A.length,idx=new Map(A.map((x,i)=>[x,i]));
 if(idx.has(r))throw Error("present");
  const input=new Int32Array(p).fill(-1),out=[],ends=[];
  for(let b=0;b<p;b++)for(let c=b;c<p;c++){
   const a=idx.get(A[b]+A[c]-r);if(a===undefined)continue;
   if(input[b]>=0||input[c]>=0||a===b||a===c)throw Error("incidence");
   input[b]=input[c]=out.length;out.push(a);ends.push([b,c]);
  }
  if(new Set(out).size!==out.length)throw Error("center repeated");
  const H=out.length,next=out.map((a,i)=>{
   const j=input[a];if(j<0)return -1;
   if(r<N/2?A[out[j]]<=A[a]:A[out[j]]>=A[a])return -1;
   const d=ends[j][0]===a?ends[j][1]:ends[j][0];
   if(A[out[j]]!==A[a]+A[d]-r)throw Error("carry");
   return j;
  });
  const order=Array.from({length:H},(_,i)=>i).sort((a,b)=>(r<N/2?1:-1)*(A[out[b]]-A[out[a]]));
  const depth=new Int32Array(H),child=Array.from({length:H},()=>[]);
  for(const i of order)if(next[i]>=0){depth[i]=depth[next[i]]+1;child[next[i]].push(i);}
  const O=depth.reduce((s,d)=>s+(d%2),0),P=Array.from({length:6},(_,j)=>depth.reduce((s,d)=>s+(d>=j),0));
  const base=new Int32Array(H),M=new Int32Array(H);
  for(const i of order.slice().reverse()){
   for(const j of child[i])base[i]+=M[j];
   M[i]=base[i];for(const j of child[i])M[i]=Math.max(M[i],base[i]-M[j]+base[j]+1);
  }
  const nu=M.reduce((s,d,i)=>s+(next[i]<0?d:0),0);if(nu>O)throw Error("parity cover");
  let s=0;for(let j=Math.max(0,...depth);j;j--)s+=((j%2)?1:-1)*depth.reduce((a,d)=>a+(d>=j),0);
  if(s!==O)throw Error("path sieve");
  return [P,O,H-nu,H-O];
}

function audit(p){
 const mod=(x,m=p)=>(x%m+m)%m,N=p*p-1;
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let nu=2;while(sq.has(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(x,e)=>{let z=[1,0];for(e=mod(e,N);e;e=Math.floor(e/2),x=mul(x,x))if(e%2)z=mul(z,x);return z};
 let h;
 outer:for(let b=1;b<p;b++)candidate:for(let a=0;a<p;a++){
  let z=[1,0],log=new Int32Array(p*p).fill(-1);
  for(let j=0;j<N;j++){let key=z[0]+p*z[1];if(log[key]>=0)continue candidate;log[key]=j;z=mul(z,[a,b]);}
  h=[a,b,log];break outer;
 }
 const [ha,hb,log]=h, rows=[];
 for(const [u,v] of [[1,0],[1,2],[0,2]])for(const r of [0,1,N-2,N-1]){
  const lam=mul(pow([ha,hb],r),pow([u,v],-1));
  const A=Array.from({length:p},(_,i)=>{const [x,y]=mul(lam,[i,1]);return log[x+p*y];});
  rows.push([u,v,r,...endpoint(A,N,r)]);
 }
 return rows;
}

function singer(q,poly){
 const P=q**3,N=q*q+q+1,mod=x=>(x%q+q)%q;
 const dig=x=>[x%q,Math.floor(x/q)%q,Math.floor(x/(q*q))];
 function mul(x,y){
  const a=dig(x),b=dig(y),w=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=a[i]*b[j];
  for(let j=4;j>=3;j--)for(let i=0;i<3;i++)w[j-3+i]+=w[j]*poly[i];
  return mod(w[0])+q*mod(w[1])+q*q*mod(w[2]);
 }
 let log;
 for(let g=2;g<P&&!log;g++){
  const tmp=new Int32Array(P).fill(-1);let x=1,j=0;
  do{tmp[x]=j++;x=mul(x,g);}while(x!==1&&j<P);
  if(j===P-1)log=tmp;
 }
 const D=Array.from({length:q},(_,x)=>log[x+q]%N).concat(0);if(new Set(D).size!==q+1)throw Error("line");
 const res=[];for(let x=0;x<N&&res.length<40;x++)if(!D.includes(x))for(const r of [0,1,N-2,N-1]){
  const A=D.map(y=>(y+r-x+N)%N);res.push(endpoint(A,N,r));
 }return res;
}
const R=[101,211,401,1009,2003].map(p=>[p,audit(p)]);
const S=[[5,[2,1,0]],[7,[2,0,0]],[11,[3,1,0]],[13,[2,0,0]]].map(([q,p])=>singer(q,p));
if(R.reduce((s,[,r])=>s+r.length,0)!==60||S.flat().length!==160)throw Error("rows");
console.log({BoseExample:R.at(-1)[1][0],SingerExample:S.at(-1)[0]});
~~~
