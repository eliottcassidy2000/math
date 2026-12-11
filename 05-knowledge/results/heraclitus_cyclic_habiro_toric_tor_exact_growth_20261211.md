# Every non-A cyclic toric pairing has exponential higher Tor

For the cyclic model \(1/d(1,q)\), let \(M_a,M_b\) be two nonzero-weight rank-one modules. The [toric tensor graph and syzygy recurrence](habiro_toric_weight_tensor_graph_and_higher_tor_20261211.md) describe each degree. They also give a sharp growth dichotomy: **higher Tor has exponential rate \(e(R)-1\) for every such pair**, where \(e(R)\) is the multiplicity of the quotient surface. Thus every non-A cyclic quotient is exponential, not just the scalar quotient. The A-type rate is 1, consistent with the known periodic groups. This is a theorem about the toric model, not a calculation of genuine analytic Habiro cohomology.

## Independent cuts give a uniform positive tensor defect

Write the minimal generators of \(M_a\) with increasing first exponent and decreasing second exponent. Each adjacent gap has the form \((\alpha,-\beta)\), with \(\alpha,\beta>0\) and \(\alpha\equiv q\beta\bmod d\). If there were a different positive solution \((\delta,\epsilon)\) with \(\delta\le\alpha\) and \(\epsilon\le\beta\), both inequalities would be strict, since the two gap coordinates are below \(d\) and equality in one forces equality in the other. Adding \((\delta,-\epsilon)\) to the earlier generator would give a same-weight point strictly between the two in both coordinates. No generator outside this open rectangle could dominate it from below, contradicting adjacency. Thus every gap is a coordinatewise minimal positive solution, and the magnitudes of any two gaps are oppositely ordered (or equal).

Take any adjacent pair \(i,i+1\) in \(M_a\) and \(j,j+1\) in \(M_b\), and look at the two crossed products \((i+1,j)\) and \((i,j+1)\). Their exponent vectors are comparable: relative to the product \((i,j)\), they are \((\alpha,-\beta)\) and \((\gamma,-\delta)\), with opposite ordering for the positive gap magnitudes. Use the larger crossed exponent vector \(W\) as the witness bidegree; it automatically has weight \(a+b\). Both crossed edges are present in the degree-\(W\) graph. No edge has both indices at or below \(i,j\), by the second-coordinate bound; none has both indices above \(i,j\), by the first-coordinate bound. So the two crossed edges belong to different components, separated by the row cut \(i\).

If several adjacent-pair witnesses occur at the same degree \(W\), a fixed row cut \(i\) can occur only once: the witness column cutoff \(j\) is the largest neighboring column of row \(i+1\), and \(j+1\) is the smallest neighboring column of row \(i\). If there are \(k\) distinct witnessed row cuts at \(W\), then at least \(k+1\) row bands contain nonempty graph components, because each cut has both adjacent rows incident to edges and no component crosses it. Thus all the witnesses at this degree give independent defects in the component formula. Summing over degrees gives the explicit uniform lower bound
\[
t_b(a)=\operatorname{length}\ker(M_a\otimes M_b\longrightarrow M_{a+b})
\ \ge\ (\mu(M_a)-1)(\mu(M_b)-1).
\]
Here \(\mu\) counts minimal generators. The argument is purely monomial, hence works over every coefficient field.

## The syzygy core has one growth factor

Work first over \(\mathbb C\) at the closed vertex. A cyclic quotient surface is a rational surface singularity, and [Artin's minimal multiplicity theorem](https://www.numdam.org/item/10.24033/asens.1326/) gives \(e(R)=\operatorname{edim}R-1\). Write \(r=e(R)-1\). On the Hirzebruch–Jung resolution chain of \(d/q=[c_1,\ldots,c_\ell]^-\), the fundamental cycle is reduced: the all-one chain is anti-nef and any nonzero anti-nef effective cycle has positive coefficient at every vertex. Consequently \(e(R)=2+\sum_j(c_j-2)\); in particular \(r>1\) exactly outside A-type.

Every first syzygy of a Cohen–Macaulay module in this local ring is Ulrich, as in [Kobayashi–Takahashi, Proposition 1.6](https://www.math.nagoya-u.ac.jp/~takahashi/umm10.pdf). Indeed choose a minimal reduction \(Q\) with \(\mathfrak m^2=Q\mathfrak m\), and reduce a minimal free presentation modulo \(Q\). The syzygy modulo \(Q\) injects into the radical of the free module modulo \(Q\), because the module is Cohen–Macaulay, and is thus killed by \(\mathfrak m\). Its number of generators equals its multiplicity, \(e(R)\) times its rank. The equality also holds summand by summand (either by this radical argument or because the Ulrich condition is additive). In the monomial syzygy splitting each target summand has rank one, so \(\mu=e(R)\) for every weight hit by the transition \(A\). The outgoing row sum of any such weight is therefore exactly \(r\). This row statement is an equality between integers counting monomial generators, independent of the ground field, so it holds for the semigroup model over arbitrary fields.

Put \(f(a)=\mu(M_a)-1\). For \(i\ge1\), the total weight of \(i\)-step walks starting at \(a\) is \(f(a)r^{i-1}\). The tensor lower bound at a reached state is \(r f(b)\). Thus, with \(C_b=\max_{c\in\mathrm{im}\,A}t_b(c)\),
\[
 f(a)f(b)r^i
 \le \operatorname{length}\operatorname{Tor}_i(M_a,M_b)
 \le f(a)C_b r^{i-1}.
\]
Both constants are finite, and \(f(a),f(b)>0\) for nonzero weights. In particular the \(i\)-th root of the length tends to exactly \(r\), without assuming that the transition graph is irreducible or has period one. If either weight is zero, positive Tor is zero as expected.

## Exact check

The replay uses the independent component graph to check the tensor lower bound and checks all syzygy-target row sums against the negative continued fraction, for coprime \(q,d\) through \(d=16\).

~~~js

function gs(d,q,a){let best=d,L=[];for(let v=0;v<d;v++){const u=((a-q*v)%d+d)%d;if(u<best){best=u;L.push([u,v]);if(u===0)break;}}return L;}
function transitions(d,q,a){const L=gs(d,q,a);return L.slice(1).map(([u,v],i)=>((a-L[i][0]-q*v)%d+d)%d);}

function tker(d,q,a,b){
const A=gs(d,q,a),B=gs(d,q,b);let loss=0;
for(let x=0;x<2*d;x++)for(let y=0;y<2*d;y++)if((x+q*y-a-b)%d===0){
const p=Array.from({length:A.length+B.length},(_,i)=>i),used=new Set();
function root(i){while(i!==p[i])i=p[i];return i;}
for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)if(A[i][0]+B[j][0]<=x&&A[i][1]+B[j][1]<=y){
const k=A.length+j;used.add(i);used.add(k);p[root(i)]=root(k);}
loss+=Math.max(0,new Set([...used].map(root)).size-1);}
return loss;}

const gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0,steps=0;
for(let d=2;d<=16;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1){
 let x=d,y=q,r=1;
 while(y){const c=Math.ceil(x/y);r+=c-2;[x,y]=[y,c*y-x];}
 for(let a=1;a<d;a++){
  const next=transitions(d,q,a);
  for(const b of next){if(gs(d,q,b).length-1!==r)throw Error([d,q,a,b,r]);steps++;}
  for(let b=1;b<d;b++){
    const lo=(gs(d,q,a).length-1)*(gs(d,q,b).length-1);
    if(tker(d,q,a,b)<lo)throw Error([d,q,a,b,lo]);cases++;
  }
 }
}
if(cases!==8855)throw Error('case count');

~~~
