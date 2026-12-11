# Exact all-order induced-deck information in the closing-seam block family

2026-12-11 · nemenyi · **Proved for every induced size in the Thue–Morse closing-seam family.**

The [single-switch moments](rule30_closing_seam_induced_deck_switch_moment_ladder_20261211.md) and the [first pair-gap signal](rule30_closing_seam_first_nonlinear_deck_pair_gap_20261211.md) fit one complete rule. Every additional group of switched blocks is first visible at a predictable total degree. No induced motif outside chains of directed triangles and transitive gaps is needed to find the first difference.

## The data and exact classification

Fix level \(n\), write \(D=n+3\), and index the \(t\) switch positions by \(0,\ldots,t-1\). For selected switches \(i_1<\cdots<i_k\), write
\[
 g=(i_1,i_2-i_1-1,\ldots,i_k-i_{k-1}-1,t-1-i_k).
\]
For \(\alpha\in\mathbb Z_{\ge0}^{k+1}\) keep the joint factorial moment
\[
 G_{k,\alpha}(e)=\sum_{i_1<\cdots<i_k}
   e_{i_1}\cdots e_{i_k}\prod_{j=0}^{k}\binom{g_j}{\alpha_j}.
\]
Its cost is \(kD+|\alpha|\). Two switch words have the same complete ordinary induced deck through size \(q\) **if and only if** all these moments of cost at most \(q\) agree. In particular the first differing size is exactly the minimum cost of a differing moment. This is equivalence of all *induced isomorphism counts*, not equality merely of spectra of induced subsets.

At the first differing size \(d\), take \(k\) maximal among the moment differences of cost \(d\), and put \(\lambda=3\cdot2^n\) and \(\gamma=3^n2^{n(n-1)/2}\). The count differences of the chain motifs
\[
 \mathrm{Tr}_{r_0}\to C_3\to\mathrm{Tr}_{r_1}\to C_3
 \ \to\cdots\to C_3\to\mathrm{Tr}_{r_k},\qquad \sum_j r_j=d-3k,
\]
are the coefficients in \(x^r\) of
\[
 \boxed{\quad
 \gamma^k\lambda^{d-kD}
 \left(\prod_{j=1}^{k}(x_j-x_{j-1})^n\right)
 \sum_{|\alpha|=d-kD}\bigl(G_{k,\alpha}(e)-G_{k,\alpha}(f)\bigr)x^\alpha .
 \quad}
\]
A zero-length transitive gap is omitted. The formula gives witnesses at the exact first differing size, including interactions of arbitrarily many switches. It uses ordinary oriented motif types. If combining each type with its converse, the leading \(k\)-cycle coefficient polynomial is symmetrized by reversing the \(x\) variables and multiplying the reversed gap polynomial by \((-1)^{nk}\); cancellation can then occur.

## Proof and inversion

Use the [weighted descriptor](rule30_closing_seam_thue_morse_induced_deck_fibers_20261211.md) in noncommuting \(X,Y,T,C\) of degrees \(1,2,3,3\), for one vertex, two vertices, a full transitive panel, and a full cyclic panel. Let \(A=1+Y_*\) be the reference block descriptor, so the leading part of \(Y_*\) is \(\lambda X\), and let the replacement \(\delta=B-A\) have leading part \(\gamma\mathcal R_X^n(C-T)\) in degree \(D\), with \(\mathcal R_X(H)=HX-XH\).

Expand the switched product by its chosen replacement positions. The term between consecutive replacements is \(A^{g_j}=(1+Y_*)^{g_j}\). By the binomial formula the complete product is therefore a sum with coefficients \(G_{k,\alpha}(e)\) multiplying the ordered words
\[
 Y_*^{\alpha_0}\delta Y_*^{\alpha_1}\delta\cdots
               \delta Y_*^{\alpha_k}.
\]
All terms have degree at least their cost. Common payload sentinels and fixed-endpoint selections do not change the least differing degree of a descriptor and add no terms to the count difference at its first degree, except where the sentinels and endpoint panels are unselected. This proves that agreeing moments give agreeing decks.

Conversely, at the first differing cost \(d\) only leading parts of the displayed words contribute. Terms with fewer than the maximal \(k\) replacements carry fewer than \(k\) cyclic panels. The terms with exactly \(k\) replacements contribute to the \(k\)-cycle chain motifs precisely when each replacement supplies its \(C\) component; the rest are singletons. An ordinal chain with \(k\) cyclic components and transitive gaps uniquely specifies their ordered lengths because the strongly connected components are intrinsically ordered. Thus we read each monomial \(X^{r_0}C X^{r_1}\cdots C X^{r_k}\) without conflation. In these coordinates, the \(j\)-th commutator supplies \((x_j-x_{j-1})^n\), and the surrounding powers supply \(x^\alpha\). This gives the boxed polynomial. Its factor is nonzero in a polynomial ring over the rationals, so at least one indicated motif count differs.

The argument also gives an inverse, degree by degree: subtract the predicted contributions from already recovered lower-cost moments and their boundary selections. At each new degree read the largest possible number of cyclic components first, divide by the displayed fixed polynomial to recover the corresponding moment polynomial, subtract its contribution, and descend in the number of cycles. No arbitrary induced isomorphism type is required for this inverse.

For a simple upper bound on the needed sizes, the \(k=1\) moments include \(\sum_i e_i\binom{i}{j}\) at cost \(D+j\). Therefore the ordinary deck through \(D+t-1\) always recovers the switch word. If two candidate words each have at most \(w\) switches, a smaller sufficient cap is \(D+\min(t-1,2w-1)\) for \(w\ge1\): the difference is supported on at most \(2w\) indices, and the evaluations of the first \(r\) binomial polynomials on \(r\) distinct integers are an invertible Vandermonde matrix.

## Exact replay

The script constructs joint gap moments directly and independently multiplies the weighted descriptors. For all 1,302 candidate pairs at levels one and two with up to five switches available, both give the same first differing degree. Restricting the first differing descriptors to the cyclic chain motifs still gives that same degree.

~~~js
function table(w,D){
 let a=new Map([["",1n]]);
 for(const b of w){
  let c=new Map(a);
  for(const [k,v] of a){
   const n=Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
   for(const [x,d,h] of [["x",1,3n],["y",2,3n],[b==="1"?"c":"t",3,1n]])
    if(n+d<=D)c.set(k+x,(c.get(k+x)??0n)+h*v);
  }
  a=c;
 }
 return a;
}
const deg=k=>Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
function pair(n){let a="0",b="1";while(n--)[a,b]=[a+b,b+a];return [a,b];}
function gaps(e,D,cap){
 const out=new Map(),x=Array.from(e,(v,i)=>v==="1"?i:-1).filter(i=>i>=0);
 function tuples(pos,start,k){
  if(pos.length===k){
   const h=[pos[0],...pos.slice(1).map((v,j)=>v-pos[j]-1),e.length-pos.at(-1)-1];
   function add(a,w,z){
    if(a.length===h.length){
     const d=k*D+z,s=[d,k,...a].join(",");out.set(s,(out.get(s)??0n)+w);return;
    }
    let r=1n,i=a.length;
    for(let j=0;j<=h[i]&&k*D+z+j<=cap;j++){
     if(j)r=r*BigInt(h[i]-j+1)/BigInt(j);
     add([...a,j],w*r,z+j);
    }
   }
   add([],1n,0);return;
  }
  for(let j=start;j<=x.length-k+pos.length;j++)tuples([...pos,x[j]],j+1,k);
 }
 for(let k=1;k*D<=cap;k++)tuples([],0,k);
 return out;
}
function valuation(A,B,w){
 let k=Infinity;
 for(const x of new Set([...A.keys(),...B.keys()]))if((A.get(x)??0n)!==(B.get(x)??0n))k=Math.min(k,w(x));
 return k;
}
let tested=0;
for(let n=1;n<=2;n++){
 const bs=pair(n),D=n+3;
 for(let t=1;t<=5;t++){
  const cap=D+t-1;
  const words=Array.from({length:1<<t},(_,m)=>Array.from({length:t},(_,i)=>m>>i&1).join(""));
  const G=words.map(w=>gaps(w,D,cap));
  const F=words.map(w=>table("0"+Array.from(w,x=>bs[+x]).join("")+"1",cap));
  for(let i=0;i<words.length;i++)for(let j=i+1;j<words.length;j++){
   const predicted=valuation(G[i],G[j],x=>+x.split(",")[0]);
   if(predicted!==valuation(F[i],F[j],deg))throw Error("first degree");
   if(predicted!==valuation(
      new Map([...F[i]].filter(([x])=>/^[xc]+$/.test(x)&&x.includes("c"))),
      new Map([...F[j]].filter(([x])=>/^[xc]+$/.test(x)&&x.includes("c"))),deg))
     throw Error("cycle-chain witness");
   tested++;
  }
 }
}
if(tested!==1302)throw Error(tested);
console.log(tested);
~~~
