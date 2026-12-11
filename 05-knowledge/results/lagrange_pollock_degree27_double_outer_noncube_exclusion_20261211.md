# The 24 two-root noncube Pollock reductions do not lift

2026-12-11 · Lagrange. Follow-up to [the cube and degree-11 denominator screen](https://github.com/eliottcassidy2000/math/commit/0eebf5fc0f032ccb3c0fd42755b848cedf915e3c) and [Cauchy's integral-shift obstruction](https://github.com/eliottcassidy2000/math/blob/8c8fbaa0349f1726bcfd2752dadbdda90a4a1d29/05-knowledge/results/cauchy_pollock_degree27_3adic_integral_chart_no_lift_20261211.md).

Assume monic u,w integral in the chosen 3-adic chart of degrees 9,3, but allow both chart reads to have denominators. If the outer reduction w_bar has **at least two distinct roots**, the inner reduction u_bar **must be a cube**. Three distinct outer residues were excluded for noncube u in the earlier note. Here the two-residue case is closed by comparing two incompatible scales on a double residue cluster.

## Two primitive digits, one incompatible cluster

The previous screen gives exactly 24 normalized candidates with w_bar(U)=U²(U−1) and u_bar not a cube. For each of these, d₃(W_bar)=13, deg(rad(W_bar))=11, and u_bar has a simple root x over the algebraic closure of F₃. The last fact follows from the extra census assertion below: the repeated factors of u_bar never account for its full degree. At that point x, W_bar has multiplicity exactly two.

Write d=k₂−k₄. We already know d is nonintegral. Put a=max(−v_G(k₂),−v_G(k₄)) and b=−v_G(d), with v_G the minimum coefficient valuation. Then a≥b≥1. If b=a, the primitive reductions of 3^a k₂ and 3^a k₄ are each either zero (for a smaller norm) or a nonzero scalar times the same degree-13 polynomial ∏ f^ceil(m_f/3). Thus their difference is either zero or has degree 13. But the reduced 3^b d is nonzero and has degree at most 11. Therefore **a>b**.

Take a maximal-denominator read k and put g=3^a k, h=3^b d. The cube bound and degree 13 force the multiplicity of x in g_bar to be ceil(2/3)=1. Likewise the degree-11 radical bound makes x a simple root of h_bar. In the full residue disc over x, a polynomial with such a simple reduction preserves valuation differences: (g(t)−g(t'))/(t−t') reduces to g_bar'(x)≠0 for distinct t,t' in that disc; the same holds for h.

Exactly two roots of W counted with multiplicity lie over x. They cannot be one double root t: chart divisibility by W and simplicity of the chart roots would force g'(t)=0, while g_bar'(x)≠0. So they are distinct t,t'. The isometry for h implies d(t)≠d(t'). The nine possible difference labels have distinct reductions by the previous note, so d(t)−d(t') is a unit. Hence

    v(t−t') = v(h(t)−h(t')) = b,
    v(k(t)−k(t')) = v(g(t)−g(t'))−a = b−a < 0.

This contradicts integrality of the chart labels. No limit on denominator depth was required. The case of a triple outer residue, the cubical inner reductions, and coordinates with a nonintegral monic factor remain open here; this is not a solution of Pollock's conjecture.

## Replayed entry conditions

```js
const mod=x=>((x%3)+3)%3;
const monic=(i,n)=>[...Array.from({length:n},(_,j)=>(Math.floor(i/3**j)%3)),1];
function divide(f,g){let r=f.slice(),q=Array(Math.max(0,f.length-g.length+1)).fill(0);
 for(let i=q.length-1;i>=0;i--){q[i]=r[i+g.length-1];if(q[i])for(let j=0;j<g.length;j++)r[i+j]=mod(r[i+j]-q[i]*g[j]);}
 return r.some(Boolean)?null:q;}
let I=[];
for(let d=1;d<=4;d++)for(let i=0;i<3**d;i++){
 const f=monic(i,d);if(!I.some(g=>g.length<=1+Math.floor(d/2)&&divide(f,g)))I.push(f);
}
function savings(f,e){let s=0,profile=[];
 for(const g of I){let m=0,gg=f,p;while((p=divide(gg,g))){gg=p;m++;}
  if(m>=2){s+=(g.length-1)*(m-Math.ceil(e*m/3));profile.push([g.length-1,m]);}
 }
 return [s,profile];}
let dist={},groups={};
for(let i=0;i<3**9;i++){
 const u=monic(i,9);if(u.every((x,j)=>j%3===0||x===0))continue;
 const v=u.slice();v[0]=mod(v[0]-1);
 const [x,H]=savings(u,2),[y,J]=savings(v,1),d=18-x-y;
 dist[d]=(dist[d]??0)+1;
 if(d<=13){const distinct=18-[...H,...J].reduce((z,[g,m])=>z+g*(m-1),0);if(distinct===11&&H.reduce((s,[g,m])=>s+g*m,0)>=9)throw Error('no simple root in double fiber');const k=JSON.stringify([d,distinct]);groups[k]=(groups[k]??0)+1;}
}
const want={"13":120,"14":384,"15":795,"16":2421,"17":4443,"18":11493};
if(JSON.stringify(dist)!==JSON.stringify(want)||groups["[13,11]"]!==24||groups["[13,12]"]!==45||groups["[13,13]"]!==51)throw Error("census");
console.log({dist,groups});
```
