# Sharp sparse-switch gate cover in cap three

Start with the [row-path gate-cover formulation](https://github.com/eliottcassidy2000/math/blob/729724f3f7f01a5161dfcb14e252f31fa3b23d3a/research/gilbreath-height-three-exact-xor-and-gate-cover.md). On a seed parity word let r be its number of switches (adjacent unequal parities). Count mixed gates in the next 2^m folding layers, m≥1, and ask for a static set of marked high bits meeting every potentially nonlinear gate. Ignore optional nonlinear pair-screen masks. The sharp worst-case size is **2r·3^(m−1)**, over seed words of unrestricted length with r switches. With pins it is an upper bound since pinned gates can be dropped.

**Proof.** Let a be the initial switch row. At gate layer j the switch row is D^j a, D=1+S over F₂. This is the literal four-vertex XOR cancellation on the four inputs around a two-gate step. A single initial switch contributes a translate (or truncation) of the Lucas mask of j. Use the ordinary minimum vertex cover of its supported path edges.

At even j, no supported offsets are consecutive, so this cover has size 2^popcount(j) before truncation. At odd j, its support consists of adjacent pairs {2u,2u+1}; choose their common vertices, costing 2^(popcount(j)−1), even if adjacent pairs touch. Each bound is sharp for an untruncated mask: each run has even length in the odd case, so its matching realizes half the edge count. A cover of a union of supports can be obtained by taking the union of their covers. Since XOR cancellations only delete edges, the bound is subadditive under superposing r pulses. Pair j=2u and 2u+1; each contributes 2^popcount(u), giving 2r times the sum over u<2^(m−1), namely 2r·3^(m−1). If the r switches are more than 2^m apart and far from the truncating boundaries, the supports are disjoint and nonadjacent throughout, and all equalities hold. A seed parity word with those switches is obtained by binary prefix integration.

This sharpens the raw r·3^m mixed-gate ledger from the [modulo 32 repair note](https://github.com/eliottcassidy2000/math/blob/bfa653bc2a35a9bb5e3997f54c4e658f9fc67b3d/research/dujella-equal-count-bank-one-prime-mod32.md). It bounds the size of a static branching cover, not the minimum computation after affine elimination, nor the number of parity switches on an unbounded prime cone. The worst-case model can seed each parity with both heights of that parity and impose no extra pins.

~~~js
function D(a){return a.slice(1).map((x,i)=>x^a[i]);}
function C(a){let z=0;for(let j=0;j<a.length;){if(!a[j]){j++;continue;}let k=j+1;while(k<a.length&&a[k])k++;z+=Math.ceil((k-j)/2);j=k;}return z;}
function cost(a,T){let z=0;for(let t=0;t<T;t++){z+=C(a);a=D(a);}return z;}
let tests=0;
for(let m=1;m<=7;m++){
 const T=2**m;for(let r=1;r<=7;r++){
 let a=Array((r+1)*(T+1)).fill(0);for(let j=1;j<=r;j++)a[j*(T+1)]=1;
 if(cost(a,T)!==2*r*3**(m-1))throw Error('sharp');tests++;
 }
 for(let q=0;q<64;q++){let a=Array.from({length:T+17},(_,i)=>+(((73*i+193*q+i*q)%151)<10)),r=a.reduce((a,b)=>a+b,0);
 if(cost(a,T)>2*r*3**(m-1))throw Error('upper');tests++;
 }
}
console.log({tests});
~~~
