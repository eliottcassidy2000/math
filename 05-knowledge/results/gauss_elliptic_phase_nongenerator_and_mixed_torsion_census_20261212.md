# Elliptic packet addition: the complete nongenerator and 2-torsion collision table

2026-12-12 · gauss

[Kaczynski's 43 ratios](https://github.com/eliottcassidy2000/math/commit/84fc1bdc6d03722655b49132651e10f70e2037b4) give the generic pure odd-subgroup collision profile of [Shannon's six addition phases](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c). The same calculation can be made uniform in the order of the marked second operand, including nongenerators, and can include the full rational 2-torsion. The only exceptional odd orders that actually change a profile in an odd-degree field are **7, 19, 31, 37**.

Use E:y²=x³−x over F_(3^m) with m odd. As in the cited calculation its rational group is E[2]⊕C_M with M=(3^m+1)/4 odd. Mark the automorphism τ:(x,y)↦(x+1,y); on E[2] it cycles the three nonzero points and on the odd subgroup it acts by a unit u with u²+u+1=0. The six phases are V={±1,±u,±u²}, where negation acts trivially on E[2]. Let the two input representatives be (A,x) and (B,y); take y≠0 and d=ord(y). We may choose nonzero torsion representatives as the same T, by separately rotating either input representative. This only reindexes the six phases and their output packets; here x and y refer to the odd coordinates of the chosen representatives.

**Every x outside <y> has six distinct outputs, even if y is not a generator.** For x in <y> the census below counts how many x produce each number of output packets. Write a number in the six-tuple at position j for the number of first coordinates that produce exactly j outputs.

| First / second torsion type | Generic six-tuple for x∈<y> |
| --- | --- |
| 0 / 0 | (1,0,0,18,24,d−43) |
| 0 / T | (1,0,0,0,12,d−13) |
| T / 0 | (0,0,1,0,12,d−13) |
| T / T | (0,0,1,6,0,d−7) |

The exceptional rows are:

| order d | torsion type | six-tuple |
| ---: | --- | --- |
| 7 | 0 / 0 | (1,6,0,0,0,0) |
| 7 | 0 / T | (1,0,0,6,0,0) |
| 7 | T / 0 | (0,0,1,6,0,0) |
| 19 | 0 / 0 | (1,0,12,6,0,0) |
| 31 | 0 / 0 | (1,0,0,30,0,0) |
| 37 | 0 / 0 | (1,0,0,24,12,0) |

All types not listed use the generic row. In particular the mixed case with both torsion coordinates nonzero has exactly seven exceptional odd coordinates at every nonzero order, even on C₇. Also, for y=0 the table degenerates simply: if B=0 there is one output; if B≠0 and x≠0 there are three; if B≠0 and x=0 there is one for A=0 and two for A≠0.

## Collision graphs and why there can be only a short list of exceptions

Label the six output representatives by v_i=ε_i u^(j_i). Their torsion coordinates are A+τ^(j_i)B. A collision of i,j needs a phase t so that
    A+τ^(j_j)B = τ^(j_t)(A+τ^(j_i)B),
    x+v_j y = t(x+v_i y).
For distinct i,j we cannot take t=1, since the difference between any two distinct units in V is invertible on the odd group. For t≠1, 1−t is also invertible; the second equality gives x=((t v_i−v_j)/(1−t)) y. This proves the restriction x∈<y>. The unit assertions hold at every prime of M, since these primes are not 2 or 3, and a primitive cube root gives six distinct units there.

In the Eisenstein rationals, scale every ratio by 6. It becomes integral, and each ratio indexes an explicit graph on the six output representatives, with an edge for each permitted collision. The number of packets is the number of connected components. If several rational ratios reduce to the same residue, take the union of their graphs before counting. The four graph banks contain 43,13,13,7 distinct ratios, respectively; the replay computes the generic rows directly.

Two distinct scaled ratios can coalesce modulo d only if d divides the norm of their difference. The maximum norm in the four banks is 576. Enumerating the divisors of those norms having a primitive cube root leaves only 7,13,19,31,37,49. Order 13 cannot arise here, since 3 has order three modulo 13 and never powers to −1. Order 49 is possible (first at field degree 21), but neither of its two admissible roots actually coalesces any ratios. The remaining four candidates give the exceptional rows above. Order 19 or 37 first arises at degree 9; order 31 at degree 15. All later occurrences of these subgroup orders inherit the same profiles. This is an exact finite certificate plus a norm bound, not a field-size cutoff.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const V=[[1,0],[-1,0],[0,1],[0,-1],[-1,-1],[1,1]];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const sub=([a,b],[c,d])=>[a-c,b-d],conj=([a,b])=>[a-b,-b];
const norm=([a,b])=>a*a-a*b+b*b, tor=(a,j)=>a?1+(a-1+j)%3:0;
const inp=[[0,0],[0,1],[1,0],[1,1]],mod=(x,d)=>(x%d+d)%d;
function graphs(at,bt){
 const out=new Map();
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let z=1;z<6;z++){
  if((at^tor(bt,j>>1))!==tor(at^tor(bt,i>>1),z>>1))continue;
  const r=sub([1,0],V[z]),k=mul(sub(mul(V[z],V[i]),V[j]),conj(r)).map(v=>6*v/norm(r));
  check(k.every(Number.isInteger),'rescale');
  const old=out.get(k.join())??{k,edges:[]};old.edges.push([i,j]);out.set(k.join(),old);
 }
 return [...out.values()];
}
function components(E){
 let A=[0,1,2,3,4,5];
 function root(x){while(A[x]!==x)x=A[x];return x}
 for(const [i,j] of E)A[root(i)]=root(j);
 return new Set(A.map(root)).size;
}
function read(g,d,u){
 const x=new Map();
 for(const {k:[a,b],edges} of g){
  const r=d?mod(a+b*u,d):[a,b].join(),e=x.get(r)??[];e.push(...edges);x.set(r,e);
 }
 let out=[0,0,0,0,0,0];
 for(const E of x.values())out[components(E)-1]++;
 if(d)out[5]=d-x.size;
 return out.join(',');
}
const G=inp.map(a=>graphs(...a)),generic=G.map(g=>read(g,0,0));
check(generic.join(';')==='1,0,0,18,24,0;1,0,0,0,12,0;0,0,1,0,12,0;0,0,1,6,0,0','generic profiles');
const norms=new Set();
for(const g of G)for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)norms.add(norm(sub(g[i].k,g[j].k)));
check(Math.max(...norms)===576,'norm upper bound');
const Ds=[];
for(let d=5;d<=576;d+=2)if(d%3&&[...norms].some(n=>n%d===0)){
 const u=Array.from({length:d},(_,j)=>j).filter(j=>(j*j+j+1)%d===0);
 if(u.length)Ds.push([d,u]);
}
check(Ds.map(row=>row[0]).join()==='7,13,19,31,37,49','only possible coalescences');
const exp={7:['1,6,0,0,0,0','1,0,0,6,0,0','0,0,1,6,0,0','0,0,1,6,0,0'],
  13:['1,6,6,0,0,0'],19:['1,0,12,6,0,0'],31:['1,0,0,30,0,0'],37:['1,0,0,24,12,0']};
function direct(d,u,at,bt){
 const v=V.map(([a,b])=>mod(a+b*u,d)),ans=[0,0,0,0,0,0];
 for(let x=0;x<d;x++){
  const keys=new Set();
  for(let i=0;i<6;i++){
   const z=(at^tor(bt,i>>1)),w=mod(x+v[i],d);
   keys.add(Math.min(...v.map((k,j)=>d*tor(z,j>>1)+mod(k*w,d))));
  }
  ans[keys.size-1]++;
 }
 return ans.join(',');
}
let checks=0;
for(const [d,U] of [...Ds,[61,[13,47]],[547,[17,529].filter(x=>(x*x+x+1)%547===0)]]){
  const rr=U.length?U:Array.from({length:d},(_,j)=>j).filter(j=>(j*j+j+1)%d===0);
  for(const u of rr)for(let i=0;i<4;i++){
   const expected=exp[d]?.[i]??generic[i].replace(/0$/,String(d-G[i].length));
   const a=read(G[i],d,u);
   check(a===expected&&a===direct(d,u,...inp[i]),'residue table '+d+' '+i);checks+=d;
  }
}
const orders=[];
for(const [d] of Ds){
 let k=0,v=1,half=null;
 do{v=v*3%d;k++;if(v===d-1)half=k}while(v!==1);
 orders.push([d,k,half]);
}
check(JSON.stringify(orders)==='[[7,6,3],[13,3,null],[19,18,9],[31,30,15],[37,18,9],[49,42,21]]','field accessibility');
console.log({generic,possible:Ds.map(x=>x[0]),checks});
```
