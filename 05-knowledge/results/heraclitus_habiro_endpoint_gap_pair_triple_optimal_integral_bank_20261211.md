# Optimal integral pair–triple banks with the endpoint gap coordinates marked

Extend the [physical mirror-forest basis](hadamard_habiro_pair_response_lattice_saturated_local_triple_carry_20261211.md) to disconnected mirror graphs, when the two **endpoint gap coordinates** \(x_1,x_r\) are given. These are not the two geometric axis intercepts; the [axis-marked integral obstruction](kaczynski_habiro_both_axis_marks_integral_pair_quotient_20261211.md) is a different problem.

On the \(r+1\) carry labels \(1,\ldots,r,*\), add the two edges \(1-*\) and \(r-(r-1)\) to the mirror graph. Let \(C'\) be the resulting number of components. For \(r\ge2\), there is a division-free basis from the two marks and exactly
\[
r-C'-1\text{ physical pairs},\qquad C'-1\text{ physical triples}.
\]
The total \(r-2\) additional measurements is minimal among fixed linear probes. The triple count is minimal even with arbitrarily many pair probes. All chosen triples are actual evaluations, not extra signed differences requiring an additional reading.

## The endpoint marks are literally incidence edges

Use the neutral-coordinate identification of the pair-lattice note: the carry incidence lattice of coordinate sum zero on \(r+1\) formal labels is isomorphic to \(B\mathbb Z^r\) via \(i\mapsto u_i=e_i-g(h_i-1)\), and responses are \(x^\mathsf{T}B^{-1}\) on that lattice. Hence the supplied values \(x_1,x_r\) give responses to \(B e_1, B e_r\).

The two exact identities are
\[
B e_1=u_1-u_*,\qquad B e_r=u_r-u_{r-1}.
\]
For the right one, \(h_r=1\), \(h_{r-1}=\alpha_r\), and \(g(h_{r-1}-1)=(\alpha_r-1)e_r\). For the left one, use \(u_*=-g(d-1)\) and the identity
\[
g(d-1)-g(h_1-1)=(\alpha_1-1)e_1-e_2.
\]
Indeed \(d-1=(\alpha_1-1)h_1+(h_1-h_2-1)\). The greedy \(h_2\)-digit in \(h_1-h_2-1\) is one less than in \(h_1-1\), with the same remainder and no \(h_1\)-digit, since \(h_1=\alpha_2h_2-h_3\) with \(0\le h_3<h_2\). The same proof covers \(r=2\).

## Select literal rows and complete the forest

Seed a forest with the two supplied endpoint edges, which are independent for \(r\ge2\). Traverse the carry word in order, adding each mirror increment \(P(w+1)-P(w)=u_{\ell(w)}-u_{\ell(d-1-w)}\), with endpoints \(P(0)=P(d)=0\). Whenever it joins components retain the **literal pair reading \(P(w+1)\)**. Its difference from this new edge is a combination of earlier increments, whose span is already known. Thus every retained reading replaces the new edge in the integral basis. At the end the forest spans all mirror edges plus both supplied marks and has \(C'\) components.

For every remaining component except the one containing label \(r\), choose an occurrence \(w\) of any label in it. Every label occurs, for the ordinary labels at least at the step ending at its denomination, and the wrap at the last step. The physical neutral triple
\[
T_w=M_1M_wM_{d-1-w}
\]
has carry response vector \(P(w+1)+u_r-u_{\ell(w)}\). The entire pair span is already known from the retained pair readings and endpoint marks. Thus the *one* new reading \(T_w\) adds a star edge joining that component to the one containing \(r\), integrally. Complete the tree and transport its incidence basis through \(B^{-1}\). The measurement rows are then a unimodular basis as claimed. Everything remains valid over every residue prime, including primes dividing \(d\).

For minimality, the span of the full pair bank plus the marks has rank \(r+1-C'\), so each triple can increase rank by at most one toward \(r\). The total-probe bound follows from the two supplied directions. Any rational null direction can be scaled to an integral one divisible by \(d\), then translated by a sufficiently large nonnegative vector divisible by \(d\); this realizes the ambiguity using actual equal-weight products of single-gap modules, with the two endpoint coordinates fixed across the products. This is a linear measurement statement, not a bound for arbitrary nonlinear use of raw lengths.

For \(1/8(1,7)\), which has \(r=7\) and \(C'=3\), one such bank is \(P(1),P(3),P(4),T_2,T_3\). The replay checks unimodularity and the identities of the physical rows in 360 cyclic charts through deck size 36, including 119 with a disconnected augmented graph.

~~~js

function sample(d,q){
 const h=[d,q];while(h.at(-1))h.push(Math.ceil(h.at(-2)/h.at(-1))*h.at(-1)-h.at(-2));
 const H=h.slice(1,-1),r=H.length;if(r<2)return;
 const g=w=>H.map(x=>{const z=Math.floor(w/x);w-=x*z;return z;});
 const U=Array.from({length:d},(_,w)=>w===d-1?r:g(w+1).findIndex((x,i)=>x!==g(w)[i]));
 const labels=Array.from({length:r+1},(_,i)=>i);
 const par=labels.slice(),root=x=>par[x]===x?x:(par[x]=root(par[x]));
 const add=(i,j)=>{i=root(i);j=root(j);if(i===j)return false;par[i]=j;return true;};
 const zero=()=>labels.map(()=>0), edge=(i,j)=>{const v=zero();v[i]++;v[j]--;return v;};
 const rows=[edge(0,r),edge(r-1,r-2)];
 add(0,r);add(r-1,r-2);
 const P=[zero()];let pairs=[];
 for(let w=0;w<d;w++){
   const a=U[w],b=U[d-1-w],e=edge(a,b);
   P.push(P.at(-1).map((x,i)=>x+e[i]));
   if(add(a,b)){pairs.push(w+1);rows.push(P.at(-1));}
 }
 const C=new Set(labels.map(root)).size;
 let triple=[];
 for(let w=0;w<d;w++)if(add(r-1,U[w])){
   triple.push(w);const e=edge(r-1,U[w]);rows.push(P[w+1].map((x,i)=>x+e[i]));
 }
 if(triple.length!==C-1||pairs.length+triple.length!==r-2||P.at(-1).some(Boolean))throw Error("count");
 // Check physical gap vectors as well as the abstract incidence determinant.
 const map=labels.slice(0,-1).map((_,i)=>g(H[i]-1).map((x,j)=>Number(i===j)-x));
 map.push(g(d-1).map(x=>-x));
 const image=z=>H.map((_,i)=>z.reduce((s,x,j)=>s+x*map[j][i],0));
 const Bcol=i=>H.map((_,j)=>i===j?(h[i]+h[i+2])/h[i+1]:Math.abs(i-j)===1?-1:0);
 if(image(rows[0]).join()!==Bcol(0).join()||image(rows[1]).join()!==Bcol(r-1).join())throw Error("endpoints");
 for(const w of pairs)if(image(P[w]).join()!==g(w).map((x,i)=>x+g(d-w)[i]).join())throw Error("physical pair");
 for(const w of triple){
   const e=edge(r-1,U[w]),row=P[w+1].map((x,i)=>x+e[i]);
   if(image(row).join()!==g(1).map((x,i)=>x+g(w)[i]+g(d-1-w)[i]).join())throw Error("physical triple");
 }
 const M=rows.map(v=>v.slice(0,-1).map(BigInt));let old=1n;
 for(let j=0;j<r-1;j++){
  const i=M.findIndex((a,i)=>i>=j&&a[j]);if(i<0)throw Error("rank");
  [M[i],M[j]]=[M[j],M[i]];
  const p=M[j][j];
  for(let i=j+1;i<r;i++)for(let k=j+1;k<r;k++)M[i][k]=(p*M[i][k]-M[i][j]*M[j][k])/old;
  for(let i=j+1;i<r;i++)M[i][j]=0n;old=p;
 }
 if(M[r-1][r-1]!==1n&&M[r-1][r-1]!==-1n)throw Error("not unimodular");
 return [r,C,pairs,triple];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;let cases=0,dis=0;for(let d=3;d<=36;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1){const s=sample(d,q);if(s){cases++;if(s[1]>1)dis++;}}
if(cases!==360||dis!==119||JSON.stringify(sample(8,7))!=="[7,3,[1,3,4],[2,3]]")throw Error("replay counts");

~~~
