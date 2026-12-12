# Minimal pendant calibration repairs arbitrary parallel seams

[Arbitrary-order hidden parallel paths](hadamard_parallel_seams_all_order_hidden_path_20261212.md) rule out every bounded-order **untagged** read. Here is a different physical interface: add a calibration seam from an existing port to a fresh isolated leaf. Then pair reads suffice again. In an isolated bundle of m>=3 parallel seams with distinct terminals at both ends, **exactly m−1 seam indices must be tagged** to guarantee recovery in this model. The lower bound still holds if every proper untagged subfamily is supplied in addition to all calibration reads with at most two active seams.

## Forward calibration and exact lower bound

For two distinct local ports x,y in module v, let d_v(x,y) be the normalized two-port deletion determinant divided by the product of the corresponding normalized single-port deletions. This rational function is nonzero because the deletion determinants are monic. For a pair of original parallel seams i,j, the normalized pair reading gives d_L(i,j)d_R(i,j), not either factor. A new pendant calibrator at the port of i on the left, tested together with original seam j, shares just the left module with j. Its pair reading therefore gives d_L(i,j) itself. Divide the parallel product to get d_R(i,j). The same operation works on the right. Tag any m−1 indices, on either side independently. Each unordered pair has a tagged endpoint index; one test per unordered pair suffices. The [local matching formula](fermat_simple_seam_pair_spectral_reconstruction_20261212.md) now recovers every coefficient of the original pencil using its baseline, singleton products, and both local factors (the normalized local matching weight is 1+d_v).

Conversely with fewer tags, at least two indices have no tag on either side. Use them as the first two vertices of the hidden interaction path and put its other asymmetry at the far end. Switch just the first interaction from right to left as in the all-order construction. Every proper untagged subfamily gives the same old reading. The all-off spectra and all singleton factors in the two tagged boards agree. Every pair involving a calibration seam agrees too: to read the shifted individual factor the calibration tag would have to touch one of the two untagged indices on the side being read. Repeated ports and disjoint modules give the same zero or unit factor in both boards. The full old coefficient still differs by t². Tags elsewhere cannot substitute for the missing comparison. This lower bound concerns *pendant tags that duplicate a designated original terminal* and reads with at most two active seams in the tagged network. It does not rule out multiport calibration rows or untagged all-seam reads.

## Repeated ports and several bundles: the component gauge

In a general marked network, a subset containing two seams using the same physical terminal contributes zero, so eliminate every such pair when calibrating. Make a variable for each normalized nonzero two-port factor d_v(x,y) (the same physical port pair always means the same variable). Whenever two incidences go to distinct opposite modules, this variable is known from the ordinary incident-pair read. When they go to one other module, insert an edge connecting their variables at the two ends, labeled by the observed nonzero product. Regard known values as anchors.

If an unknown variable has no such ordinary direct read, its two ports must each have the same *single* opposite module: otherwise two available incidences from distinct ports could be chosen going to different modules, giving the read. Consequently each wholly unanchored component is bipartite inside one parallel bundle. Along its edges known products propagate by reciprocal division. An unanchored connected component has exactly one formal multiplicative degree of freedom, scaling one side by lambda and the other by lambda^(-1); this follows by following a spanning tree, and even cycles impose only consistency on the given products. One calibrated port anchors every component having a variable incident to that port. Thus the general tag placement can be phrased as covering those components, followed by the same local matching-square reconstruction. This is a sufficient physical strategy and an exact algebraic description of the unresolved pair-factor equations, not a claim that all formal scalings can be realized by matrices or that all components are needed by every possible higher-coefficient reader.

The distinction is between invisible higher interactions and a missing comparison frame: arbitrarily many higher untagged reads can agree, yet a calibrated local factor breaks the relevant reciprocal freedom at degree two.

## Literal replay

The two hidden-path boards through seven seam indices are tested over F_4. The insufficient-tag case compares 320 normalized pair readings at two nonzero spectral points, and the sufficient-tag case decodes both factors in 110 tests. The symbolic proof covers every coefficient and every allowed read.
```js
const mul=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0),I=[0,1,3,2];
function det(A,t){
 const C=A.map((r,i)=>r.map((x,j)=>x^(i===j?t:0)));let d=1;
 for(let i=0;i<C.length;i++){
  let r=i;while(r<C.length&&!C[r][i])r++;if(r===C.length)return 0;
  [C[r],C[i]]=[C[i],C[r]];const p=C[i][i];d=mul(d,p);
  for(let j=i+1;j<C.length;j++)if(C[j][i]){const a=mul(C[j][i],I[p]);for(let k=i;k<C.length;k++)C[j][k]^=mul(a,C[i][k]);}
 }
 return d;
}
function board(m,split){
 const N=4*m,A=Array.from({length:N},()=>Array(N).fill(0));
 function knob(h,i,j){for(let u=0;u<2;u++)for(let v=0;v<2;v++){const x=2*m*h+2*i+u,y=2*m*h+2*j+v;A[x][y]=A[y][x]=1;}}
 for(let j=1;j<m-2;j++){knob(0,j,j+1);knob(1,j,j+1);}
 knob(1,m-2,m-1);knob(split?0:1,0,1);return A;
}

function extend(A,m,tags){
 const n=A.length,D=A.map(r=>r.concat(Array(tags.length).fill(0)));
 for(let i=0;i<tags.length;i++)D.push(Array(n+tags.length).fill(0));
 const E=Array.from({length:m},(_,j)=>[2*j,2*m+2*j]);
 tags.forEach(([side,j],i)=>E.push([2*m*side+2*j,n+i]));
 return {D,E};
}
function p(Q,t,S){for(let i=0;i<Q.E.length;i++){const [a,b]=Q.E[i];Q.D[a][b]=Q.D[b][a]=+(S.includes(i));}return det(Q.D,t);}
function read(Q,t,i,j){const d=p(Q,t,[]),a=p(Q,t,[i])^d,b=p(Q,t,[j])^d;
 const x=p(Q,t,[i,j])^p(Q,t,[i])^p(Q,t,[j])^d;
 if(!a||!b||!d)throw Error("nonunit");
 return mul(mul(x,d),I[mul(a,b)]);
}
let equal=0,recovered=0;
for(let m=3;m<=7;m++){
 const A=board(m,false),B=board(m,true),tags=Array.from({length:m-2},(_,j)=>[j&1,j+2]);
 const L=extend(A,m,tags),R=extend(B,m,tags),U=extend(A,m,tags.concat([[1,0]]));
 for(const t of [2,3]){
   for(let a=0;a<L.E.length;a++)for(let b=a+1;b<L.E.length;b++){
    if(read(L,t,a,b)!==read(R,t,a,b))throw Error("under-tag leakage");equal++;
   }
   for(let a=0;a<m;a++)for(let b=a+1;b<m;b++){
    const j=U.E.findIndex((_,i)=>i>=m&&(U.E[i][0]>>1)%m===a),k=U.E.findIndex((_,i)=>i>=m&&(U.E[i][0]>>1)%m===b);
    if(j<0&&k<0)throw Error("uncovered");
    const i=j>=0?j:k,other=j>=0?b:a,port=U.E[i][0],side=+(port>=2*m);
    const has=(h)=>A[2*m*h+2*a][2*m*h+2*b], want=h=>1^(has(h)?mul(I[t],I[t]):0);
    const x=read(U,t,i,other), prod=read(U,t,a,b);
    if(x!==want(side)||mul(prod,I[x])!==want(1-side))throw Error("calibration");recovered++;
   }
 }
}
console.log({equal,recovered});
```
