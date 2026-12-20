# An omitted sextic root bin does not invalidate vertex certificates

[Littlewood’s 43-site sextic argument](https://github.com/eliottcassidy2000/math/blob/4fbf4e35ed592a375349f37692d6b1f75aaabab8/research/littlewood-gilbreath-sextic-forty-three-site-bound.md) uses bounded endpoint-sign polyhedra to justify checking nonsingular four-equation systems. At 42 sites its budget can omit a root of the monic quartic second difference, so the compactness argument no longer applies. **Boundedness is unnecessary.** Every candidate weak sign polyhedron still contains a vertex if it is nonempty. The four-by-four determinant method remains valid on that new omission case.

Write P(x)=x⁴+ax³+bx²+cx+d. The sign conditions are affine inequalities in (a,b,c,d). At 42 sites there are 35 starting windows, and the total root crossing budget is 40. The quartic row contributes at most four intervals of width five. If a candidate discards more than one quartic bin it cannot cover the 35 starts, so at least three distinct quartic unit bins are marked. Their endpoints include at least four distinct integers, even if some bins touch. The corresponding constraint normals, up to sign, are the four-evaluation vectors (x³,x²,x,1), and four of them form an invertible Vandermonde matrix. Hence the complete normal set spans R⁴.

Here is a direct vertex argument requiring neither boundedness nor any LP black box. Start at any point satisfying the weak sign inequalities. If the active normals do not span R⁴, pick a nonzero vector annihilated by them. Some inactive normal is not orthogonal to it, because all normals span. Choose a sign for that vector which decreases the slack of that inequality and move to the first new boundary. This step has finite positive length; previously active inequalities stay equalities. The new normal is independent of the old span because it was not orthogonal to the direction. Repeat at most four times. This produces a point where four linearly independent equalities hold, so evaluating all nonsingular four-row intersections still exhausts feasibility, including when the region is unbounded in some directions.

With three genuine strict quartic crossings its fourth root is real and distinct: a quartic has real coefficients and nonreal roots in pairs, and making one of the three simple crossing roots into an odd-multiplicity repeated crossing would require degree at least five. Thus the omitted quartic root's rank is a finite choice for the sign tests. If an enumerated system has a weak feasible point, that by itself still does not prove a valid cover: it may have endpoint zeros. For strict feasibility, append a common slack variable ε with 0≤ε≤1 and maximize ε. Wherever a positive ε is feasible, the bounded objective has an attained maximum on the closed polyhedron, and a vertex on the maximizing face by the same spanning-normal argument in dimension five (the ε bound supplies the fifth direction). Check five active rows and require ε>0.

This removes the obstacle to reusing the determinant certificate. The discrete cover exhaustion below supplies the additional finite step.

## Completed 42-site certificate

The exhaustion is now complete: **42 strictly increasing sextic values force a bad consecutive eight-site board**. The six possible omission inventories are listed in the replay below. Their exact endpoint feasibility counts are 92, 0, 624, 64, 412, 16; all 1,208 systems are infeasible even with weak inequalities. This improves the upper bound by one, not a sharpness claim.

The input starts run from 0 through 34. A sign crossing at signed order 2+k with integer bin b covers starts b−(4−k) through b, clipped at the ends. The degree-six inventory consists of four width-five intervals, three width-four, two width-three and one width-two. Omitting unused intervals can spend at most five of the forty potential slots. Take a minimal cover, so starts and ends are strictly increasing: an interval contained in another would be redundant. Consecutive intervals may overlap by less than the smaller width or touch at consecutive integers. Left clipping, adjacent overlaps, and right clipping consume exactly the excess potential slots. This accounts for all inventories, with no restrictions on matters such as comparisons at already discarded windows. For degree ≤5 there are at most 26 spoiled starts on an eight-site window, so it cannot cover all 35.

For complete adjacent rows, strict parent crossings interlace the child bins. If the parent bins start at a and a+1, the parent values at a,a+2 have the same sign, opposite at a+1; its forward difference therefore crosses inside the bin at a. Otherwise the child crosses between the parent roots A and B−1 by opposite signs there. For complete rows the mean root plus half the difference order is invariant (compare the two highest coefficients). Intersection of the resulting open unit centroid intervals is necessary. If one root from a row is missing and sign tests are required, all other roots have witnessed strict crossings, so the last root is real and simple; its rank is enumerated. A linear row omitted entirely needs no sign tests. The exact determinant check above now applies.

~~~js
function run(omit){
 const N=42,W=35,l=[5,4,3,2], n=[4,3,2,1].map((a,i)=>a-omit[i]);
 const M=n.reduce((a,b)=>a+b,0),D=n.reduce((a,b,i)=>a+b*l[i],0)-W;
 const O=new Int8Array(M),R=[[],[],[],[]];let tests=0;
 function diff(k,x,p){return k?diff(k-1,x+1,p)-diff(k-1,x,p):x**p;}
 function det(A){return A.length===1?A[0][0]:A[0].reduce((u,v,j)=>
   u+(j%2?-v:v)*det(A.slice(1).map(r=>r.filter((_,k)=>j!==k))),0n);}
 function certify(ins){
  tests++;
  let H=[];
  for(let k=0;k<4;k++)for(let i=0;i<R[k].length;i++){
   let b=R[k][i],s=(-1)**(k+i+Number(omit[k]&&i>=ins[k]));
   for(const [x,t] of [[b,s],[b+1,-s]])H.push([3,2,1,0,4].map(p=>BigInt(t*diff(k,x,p))));
  }
  for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let k=j+1;k<H.length;k++)for(let l=k+1;l<H.length;l++){
   const S=[H[i],H[j],H[k],H[l]],d=det(S.map(v=>v.slice(0,4)));if(!d)continue;
   const a=[0,1,2,3].map(k=>det(S.map(v=>v.slice(0,4).map((x,i)=>i===k?-v[4]:x))));
   if(H.every(v=>{let w=v[4]*d+v.slice(0,4).reduce((s,x,i)=>s+x*a[i],0n);return d>0n?w>=0n:w<=0n;}))
     throw Error(JSON.stringify({omit,R,ins}));
  }
 }
 function ranks(i,a){if(i===4){certify(a);return;}for(let t=0;t<=(omit[i]?R[i].length:0);t++)ranks(i+1,a.concat(t));}
 function grade(j,x,spare){
  const k=O[j],b=x+l[k]-1;
  if(b<0||b+1>=N-(k+2)||(R[k].length&&b<=R[k].at(-1)))return;
  R[k].push(b);
  if(j===M-1){
   let ok=true,lo=Infinity,hi=-Infinity;
   for(let a=0;a<3&&ok;a++)if(!omit[a]&&!omit[a+1])
    for(let t=0;t<R[a+1].length;t++)if(R[a+1][t]<R[a][t]||R[a+1][t]>=R[a][t+1]){ok=false;break;}
   if(ok){for(let a=0;a<4;a++)if(!omit[a]){let c=12/R[a].length*R[a].reduce((x,y)=>x+y,0)+6*a;
    lo=Math.min(lo,c);hi=Math.max(hi,c);}if(hi<lo+12)ranks(0,[]);}
  }else for(let s=0;s<=spare&&s<Math.min(l[k],l[O[j+1]]);s++)grade(j+1,x+l[k]-s,spare-s);
  R[k].pop();
 }
 function visit(j){if(j===M){for(let s=0;s<=D;s++)grade(0,-s,D-s);return;}
  for(let k=0;k<4;k++)if(n[k]){n[k]--;O[j]=k;visit(j+1);n[k]++;}
 }
 visit(0);return tests;
}
const out=[[0,0,0,0],[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,1,1]].map(run);
if(String(out)!=="92,0,624,64,412,16")throw Error(out);
~~~
