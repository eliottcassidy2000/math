# A shifted six-wrap and a path give 54 translations from the 24-cell to a tesseract

The unchanged normalized 24-cell admits a dissection to the equal-volume tesseract with **54 translations**. This improves the [62-shift fixed-box optimum](mondrian-24-cell-rooted-tree-width-transfer-62.md) and the [57-shift translated-box fork](lagrange-mondrian-24-cell-six-shift-wrap-57.md). The universal lower bound is still six. This is an upper bound, not a minimum.

Use the parity lattice and the box [-1,1]² × [0,2] × [0,1]. In the upper half of the 24-cell the two wrap displacements are zero and 2e₂ (axes numbered from zero). In the lower half they are (±1,±1,1,1), giving four. Every displacement occurs on the interior of at least one orthant. This is the 1+2 seam split described in the [lattice-wrap placement card](https://github.com/eliottcassidy2000/abstract-structures/blob/65654075c5ba9e59d170b98da3ba3fd9463107a3/concepts/tiling-geometry/parity-placement-lowers-lattice-wrap-cost.md).

Use the path 0→1→2→3. With t=2^(−1/4), donor factors are t,t²,t³. At the second and third cuts complement the normalized donor; do not complement any receiver. Use the same three-label primitive as before: for oriented normalized coordinates x,y, the regions are (x≤θ and x+θy≤1), (x≥θ and x+θy≤1), and (x+θy≥1), with displacements (0,0),(−θ,1),(θ−1,1/θ−1). When the donor is complemented replace dx by θ−1−dx. At each cut, multiply donor width by θ and divide receiver width by θ. Displacements must be multiplied by the *current* widths before adding them. Final widths are all 2t.

The 16 orthants and 27 label words give 106 positive-volume cells with 54 distinct exact physical displacement vectors. Feasibility is strict Fourier–Motzkin elimination in Q(2^(1/4)); finite full-dimensional cell closures account for boundaries. Counting normalized shifts rather than their word labels gives a direct certificate.

## Exact replay

Load the field operations from the [153-shift replay](mondrian-24-cell-tesseract-153-net-translations.md) through sign(x), then pow and feasible from the [62-shift replay](mondrian-24-cell-rooted-tree-width-transfer-62.md), replacing the constant-row test by sign(row[4]) >= 0 for strict feasibility. Run:
```js
function count(maskBox,steps,fx,fy) {
 const o=[0,1,2].map(i=>(maskBox>>i&1)-1).concat(0);
 const full=new Set();let cells=0;
 for(let mask=0;mask<16;mask++){
   const sg=Array.from({length:4},(_,i)=>mask>>i&1?1:-1);
   const z=sg[3]<0?1:0;
   const head=sg.slice(0,3).map((s,i)=>{
     if(!z)return o[i]===0&&s<0?2:0;
     return o[i]===-1?-s:1;
   });
   const d=head.concat(z),w=[2,2,2,1],base=[[O,O,O,O,int(-2)]];
   for(let i=0;i<4;i++){
      let r=Array(5).fill(Z);r[i]=O;r[4]=int(-1);base.push(r);
      r=Array(5).fill(Z);r[i]=int(-1);base.push(r);
   }
   for(let k=0;k<27;k++){
     let C=base.slice(),X=sg.map((s,i)=>({a:F([s,0,0,0],BigInt(w[i])),b:F([d[i]-o[i],0,0,0],BigInt(w[i]))}));
     let widths=w.map(int),D=d.map(int);
     for(let j=0,m=k;j<3;j++,m=Math.floor(m/3)){
       let [i,l,p]=steps[j],t=pow(T,p),u=pow(A,p),b=sub(u,O),q=m%3;
       let xv=!!(fx>>j&1),yv=!!(fy>>j&1),x=X[i],y=X[l],flip=x=>({a:neg(x.a),b:sub(O,x.b)});
       if(xv)x=flip(x);if(yv)y=flip(y);
       function mark(U,V,W){let r=Array(5).fill(Z);r[i]=mul(U,x.a);r[l]=mul(V,y.a);r[4]=sub(add(mul(U,x.b),mul(V,y.b)),W);C.push(r)}
       if(q===0){mark(O,Z,t);mark(O,t,O)}
       if(q===1){mark(neg(O),Z,neg(t));mark(O,t,O)}
       if(q===2)mark(neg(O),neg(t),neg(O));
       let dx=[Z,neg(t),sub(t,O)][q],dy=[Z,O,b][q];
       if(xv)dx=sub(sub(t,O),dx);if(yv)dy=sub(b,dy);
       D[i]=add(D[i],mul(widths[i],dx));D[l]=add(D[l],mul(widths[l],dy));
       widths[i]=mul(widths[i],t);widths[l]=mul(widths[l],u);
       X[i]={a:mul(X[i].a,u),b:mul(add(X[i].b,dx),u)};
       X[l]={a:mul(X[l].a,t),b:mul(add(X[l].b,dy),t)};
     }
     if(feasible(C)){cells++;full.add(D.map(x=>x.c.join(",")+"/"+x.d).join("|"))}
   }
 }
 return [full.size,cells];
}


const result = count(4,[[0,1,1],[1,2,2],[2,3,3]],6,0);
if(result.join()!=="54,106")throw Error("expected 54 net shifts and 106 cells");
```
