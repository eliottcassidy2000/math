# Complete endpoint counting series for the odd antipodal three-step digraph

2026-12-10 · cauchy

This completes the multiplicities left open by the [Fibonacci count for large odd endpoints](cauchy_lovasz_antipodal_odd_endpoint_fibonacci_counts_20261210.md). The graph in doubled coordinates has steps −3,−1,+1 on Z/n, n odd; H(n,e) counts directed Hamilton paths from 0 to e. On the three-vertex base case we discard the loop from step −3, which cannot contribute anyway. For the original progression nearest the antipode, use e=2(t−s) mod n. This is a special Cayley family, not the general [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

## All even endpoints

Write e=2+2i and b=n−e=1+2j. Put D(z)=1−z−2z²+z⁴ and E(z)=1−z²−2z³−z⁴. Then
$$\sum_{i,j\ge0}H(3+2i+2j,2+2i)x^iy^j=\frac{N(x,y)}{(1-x)D(x)E(y)}.$$
The coefficient columns of the numerator are y^0 through y^4, and its rows x^0 through x^4:
~~~text
 1   1   1  −1  −1
 1   0  −1   1   1
−4  −2   0   3   2
 0   0   2   1   0
 1   1  −1  −2  −1
~~~
This yields separate linear recurrences in the two lengths, with a joint numerator. In particular the even spectrum does **not** have the right-arc periodicity of the large odd endpoints.

## Three small odd rows

For e=1,3,5 write R_e(z)=sum over j≥0 of H(e+2+2j,e) z^j. The exact rows are
$$R_1(z)=\frac{1+z-z^3}{D(z)},\qquad
R_3(z)=\frac{3-3z^2-4z^3+z^4+z^5}{D(z)(1-z^3)},\qquad
R_5(z)=\frac{1-z^2}{D(z)}.$$
The previously proved remaining rows are e=7+2i with b=2+2j, where the count is zero for j≡2 mod 3 and otherwise A_i, with A(z)=(1+z)^2/[(1−z−z²)(1+z+z²)].

For example, the one-variable series counting all paths starting at 0 by z^((n−3)/2) is the even series at x=y=z, plus R_1+zR_3+z²R_5+z³A(z)(1+z)/(1−z³). Multiplying each coefficient by n gives the total over all starts.

## Why finite checks prove the rational identities

The [weighted frontier](cauchy_lovasz_antipodal_odd_endpoint_fibonacci_counts_20261210.md) uses the active degree bits and connectivity partition. Let T be two homogeneous steps; let P be the degree-10 prefix annihilator from that proof, and B(T)=T⁴−T²−2T−1. As before, a cut before the final boundary and after the marked end produces a single terminal functional applied to powers of T.

- In the even sector, take the left cut just after e−7, which is at least 7 for i≥6. In the prefix the end is either a pin (last for b=1, first for b=3) or absent. P annihilates the state after vertex 7 for all three patterns. For fixed j, the remainder after the left cut is a linear functional independent of i, hence its reading has P as a recurrence from i=6. A fixed linear combination of readings in the y direction has the same property.
- After the end has been forgotten at e+3, the right-arc operator is homogeneous up to the final boundary. For even e, b≥11 (j≥5) suffices. The post-end vectors for i=0,1 are annihilated by T P(T), of degree 11. For i=2,…,15 the certificate only needs the smaller T²B(T) of degree 6. Thus for each i=0,…,15 the defect of the proposed right recurrence B has its respective recurrence for j≥5; checking defects at j=1,…,15 is enough. Fixing j, the same right defect inherits P in i from i=6, so its vanishing on i=0,…,15 extends it to all i. This proves that multiplying by E(y) kills all coefficients of y-degree at least 5.
- Let the left defect be the coefficient after multiplication by (1−x)D(x), starting at i=5. It is a combination of five shifts and the current reading. It inherits P from i=11, where even the earliest input has i≥6. For each j=0,…,4, the checks through i=20 cover the ten necessary initial values from i=11. Then for each i the left defect also inherits B in j from j=1, so those five tested j values suffice. The numerator of the joint product is therefore supported in the displayed rectangle. Its 25 coefficients are computed exactly in the replay.
- For each small odd row, the right cut at e+3 and b≥10 (j≥4) gives its own exact vector annihilator, of degree 10 or 11. For each proposed denominator of degree d, the convolution inherits that vector recurrence from j=4+d. The code checks the coefficients through the entire initial segment, including one full recurrence order starting there. After the proposed numerator coefficients no nonzero defects remain.

No fit to a finite table is used as an extrapolation premise. Finite replay establishes the annihilators as integer vector identities and checks the necessary initial values.

```javascript

function board(n,e,t=n-4,snap=null,at=-1) {
 const goal=v=>v===0?2:v===e?1:3;
 const arc=(u,v)=>{const d=(v-u+n)%n;return d===1||d===n-1||d===n-3};
 let V=[],S=new Map([["",1n]]);
 function add(v, forget=-1) {
   const w=V.length; let edge=[];
   V.forEach((u,j)=>{if(arc(u,v))edge.push([j,w]);if(arc(v,u))edge.push([w,j])});
   V.push(v);const k=V.indexOf(forget), G=V.map(goal), T=new Map();
   for(const [s,weight] of S) {
     let a=[...s].map(Number),D=a.filter((_,i)=>i%2===0),C=a.filter((_,i)=>i%2===1);
     D.push(0);C.push(w);
     function rec(i,D,C) {
       if(i===edge.length) {
         if(k>=0&&D[k]!==G[k])return;
         let seen=new Map(), out="";
         for(let j=0;j<V.length;j++)if(j!==k) {
           if(!seen.has(C[j]))seen.set(C[j],seen.size);
           out+=D[j]+""+seen.get(C[j]);
         }
         T.set(out,(T.get(out)??0n)+weight);return;
       }
       rec(i+1,D,C);
       const [x,y]=edge[i];
       if(C[x]===C[y]||(D[x]&2)||(D[y]&1)||!(G[x]&2)||!(G[y]&1))return;
       let E=D.slice();E[x]|=2;E[y]|=1;rec(i+1,E,C.map(z=>z===C[y]?C[x]:z));
     }
     rec(0,D,C);
   }
   if(k>=0)V.splice(k,1);
   S=T;
 }
 if(snap===null){for(let i=n-3;i<n;i++)add(i);}
 else{V=[n-3,n-2,n-1,at-2,at-1,at];S=snap;}
 for(let i=at+1;i<=t;i++)add(i,i>=3?i-3:-1);
 if(t<n-4)return S;
 return [...S].reduce((a,[s,w])=>a+(V.every((v,i)=>+s[2*i]===goal(v))?w:0n),0n);
}

function chk(v,step,c) {
 const u=new Map();
 for (const a of c) {
   for (const [k,x] of v)u.set(k,(u.get(k)||0n)+BigInt(a)*x);
   v=step(v);
 }
 return [...u.values()].every(x=>!x);
}

const T=v=>board(100,-1,12,v,10);
const P=[0,1,1,-3,-4,1,5,2,-2,-2,1], B=[-1,-2,-1,0,1];
const dx=[1,-2,-1,2,1,-1],dy=[...B].reverse();
const nums=[
 [1,1,1,-1,-1],
 [1,0,-1,1,1],
 [-4,-2,0,3,2],
 [0,0,2,1,0],
 [1,1,-1,-2,-1]
];
const assert=x=>{if(!x)throw Error("certificate failed")};
for(const e of [-1,97,99])assert(chk(board(100,e,7),T,P));
const g=Array.from({length:21},(_,i)=>Array.from({length:20},(_,j)=>board(3+2*(i+j),2+2*i)));
for(let i=0;i<=15;i++){
 const e=2+2*i, q=board(100,e,e+3);
 assert(chk(q,T,i<2?[0,...P]:[0,0,...B]));
 for(let j=1;j<=15;j++)
   assert(B.reduce((s,c,k)=>s+BigInt(c)*g[i][j+k],0n)===0n);
}
function conv(i,j,c,d) {
 let s=0n;
 for(let l=0;l<c.length&&l<=i;l++)for(let m=0;m<d.length&&m<=j;m++)s+=BigInt(c[l]*d[m])*g[i-l][j-m];
 return s;
}
for(let i=5;i<=20;i++)for(let j=0;j<=4;j++)assert(conv(i,j,dx,[1])===0n);
for(let i=0;i<=4;i++)for(let j=0;j<=4;j++)assert(conv(i,j,dx,dy)===BigInt(nums[i][j]));
const D=[1,-1,-2,0,1];
const oddSmall=[
 [1,D,[1,1,0,-1],[0,0,-1,-2,1,5,4,-1,-3,-1,1]],
 [3,[1,-1,-2,-1,2,2,0,-1],[3,0,-3,-4,1,1],[0,...P]],
 [5,D,[1,0,-1],[0,...P]]
];
for(const [e,den,num,q] of oddSmall){
 assert(chk(board(100,e,e+3),T,q));
 const len=4+(q.length-1)+(den.length-1);
 const seq=Array.from({length:len},(_,j)=>board(e+2+2*j,e));
 for(let j=0;j<len;j++){
  let c=0n;
  for(let k=0;k<den.length&&k<=j;k++)c+=BigInt(den[k])*seq[j-k];
  assert(c===BigInt(num[j]??0));
 }
}
console.log("bivariate and three exceptional-row certificates passed");

```

## Three fresh archive draws

- [May good-cut bivariate series](https://github.com/eliottcassidy2000/math/commit/9a466a97adc25921881be1092f27743240cb0a37) separated size and cut number instead of collapsing directly to a diagonal. Here keeping both circumferential lengths is what exposes two different denominator factors.
- [August typed lonely-runner equality boundary](https://github.com/eliottcassidy2000/math/commit/fd7240f0b2994dbe0d31e3556d64404fd76a3a1c) completed the exceptional two-centre case separately, warning that clean bulk laws need not cover short boundary rows. Here e=3 contributes an extra genuine cubic factor.
- [November degree-three metagraph incidence](https://github.com/eliottcassidy2000/math/commit/d26853bfadfaeed574d306b53b63239bb5a1c69f) gives an exact two-sided tribonacci series with a joint numerator. It suggested looking for independent left/right annihilators, not assuming the counts factor as a product.

The recent crossing-chain small transfer and Pollock invisible-mask rational detector suggest the same standard of proof: compress the readout after identifying precisely which marked states survive. The recurrences here are separate from those results.
