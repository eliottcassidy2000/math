# Twenty-eight convex pieces for the regular 24-cell to rotated tesseract

The [rank-five thirty-shift chart](https://github.com/eliottcassidy2000/math/blob/a1f21290069057f4b7b4c2ecab43119009e9f9d5/research/mondrian-24-cell-rank-five-thirty-translations.md) admits a smaller placement. Use precisely its Y,T and source P, but choose p=(210,107,20,-170)/512. The strict integer-algebra census in that chart gives 42 candidate box addresses, 109 nonempty full-dimensional orthant/address cells, and exactly 28 distinct net shifts. This is an upper bound for the undeformed pair, not a claim of optimality.

The labels are:
```
0,0,0,0,0
1,0,0,0,0
0,0,2,0,0
-1,0,2,2,0
0,0,2,2,0
0,1,1,1,-1
-1,1,3,1,-1
-1,1,1,1,1
0,1,1,1,1
-1,1,3,1,1
-2,1,3,3,1
-1,1,3,3,1
1,0,2,0,0
-1,0,4,2,0
1,1,1,1,-1
0,1,3,1,-1
0,1,3,1,1
-2,1,5,3,1
0,0,0,2,0
-1,1,3,3,-1
-1,1,1,3,1
-1,0,2,0,2
0,0,2,0,2
-1,0,2,2,2
-2,0,4,2,2
0,0,2,2,2
-1,0,4,2,2
-2,0,4,4,2
``

The intermediate placement (57,30,20,-42)/128 had 29 shifts and 117 cells, so simply optimizing raw cell count would not have found the better chart. The final exact comparison used 722649 sign checks and 2856 elimination calls. Scale Y by 512 now, use integer right-hand point (210,107,20,-170), and use the same 8-dimensional integer algebra and strict Fourier-Motzkin algorithm of the thirty-shift proof; all sign intervals separate strictly or the coefficient vector is identically zero.

Euler's [convex merging lemma](https://github.com/eliottcassidy2000/math/blob/c9b54aa127721a5af920c6dc3a9b594316b8f909/research/euler-mondrian-24-cell-thirty-convex-pieces.md) applies unchanged. The net label determines the sign half x1>=0 or x1<=0 by its delta0 entry: all additional cut orthants within that half can be merged into P intersect (target minus displacement) intersect that half. These intersections are convex, have pairwise disjoint interiors, and cover P. Therefore this is literally a 28-piece convex translational dissection.

## Executable certificate (JavaScript, no floating point tests)

```js
function run(pin,den){
const n=8,Z=()=>Array(n).fill(0n),mk=(val,i=0)=>{let r=Z();r[i]=BigInt(val);return r},add=(a,b)=>a.map((v,i)=>v+b[i]),neg=a=>a.map(v=>-v),sub=(a,b)=>add(a,neg(b)),scale=(a,k)=>a.map(x=>x*BigInt(k));const mul=(a,b)=>{let r=Z();for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j]){let v=a[i]*b[j],ap=(i%4)+(j%4),cp=Math.floor(i/4)+Math.floor(j/4);let accum=(p,c,v)=>{while(p>=4){p-=4;v*=2n}r[p+4*c]+=v};if(cp===2){accum(ap+2,0,v);accum(ap,0,-v)}else accum(ap,cp,v)}return r};const R=10n**40n,L=11892071150027210667174999705604759152929n,H=L+1n;
function isqrt(x){let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
const CL=isqrt(L*L-R*R),CH=isqrt(H*H-R*R)+1n;
const lo=Array.from({length:8},(_,i)=>L**BigInt(i%4)*CL**BigInt(i>>2)*R**BigInt(4-i%4-(i>>2))),hi=Array.from({length:8},(_,i)=>H**BigInt(i%4)*CH**BigInt(i>>2)*R**BigInt(4-i%4-(i>>2)));
let checks=0;function sign(a){checks++;if(a.every(x=>x===0n))return 0;let l=0n,h=0n;for(let i=0;i<8;i++){l+=a[i]*(a[i]>0n?lo[i]:hi[i]);h+=a[i]*(a[i]>0n?hi[i]:lo[i])}if(l>0n)return 1;if(h<0n)return -1;throw Error("unclear "+a)}
const one=mk(1),a=mk(1,1),a2=mk(1,2),c=mk(1,4),t=sub(a2,one),w=[one,mul(a2,c),mul(a,c),c], b=[w,[neg(c),a2,neg(mul(a,t)),neg(t)],[neg(mul(a,c)),Z(),a2,neg(mul(a,t))],[neg(mul(a2,c)),Z(),Z(),a2]];
const Y=b.map(row=>row.map(x=>scale(mul(x,a2),den/4))),dot=(r,s)=>r.reduce((u,x,i)=>add(u,mul(x,s[i])),Z()),T=[w,[Z(),mk(2),Z(),Z()],[Z(),Z(),mk(2),Z()],[Z(),Z(),Z(),mk(2)]],B=Y.map(row=>T.map(col=>dot(row,col)));
const p=pin.map(x=>mk(x)),mins=Y.map(r=>r.reduce((v,x,i)=>add(v,i===0?(sign(x)<0?x:Z()):neg(sign(x)<0?neg(x):x)),Z())),maxs=Y.map(r=>r.reduce((v,x,i)=>add(v,i===0?(sign(x)>0?x:Z()):sign(x)<0?neg(x):x),Z()));
let candidates=[];function rec(j,l){if(j<0){candidates.push(l.slice());return}let off=Z();for(let k=j+1;k<4;k++)off=add(off,scale(B[j][k],l[k]));for(let v=-32;v<=32;v++){let shift=add(off,scale(B[j][j],v));if(sign(sub(add(shift,maxs[j]),p[j]))<0||sign(sub(add(p[j],mk(den)),add(shift,mins[j])))<0)continue;l[j]=v;rec(j-1,l)}}rec(3,[0,0,0,0]); 
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let c=a%b;a=b;b=c}return a};const normalize=row=>{let g=0n;for(let a of row)for(let b of a)g=gcd(g,b);return g>1n?row.map(a=>a.map(v=>v/g)):row};
let calls=0;function feasible(rows,dim){calls++;let clean=[],dups=new Set();for(let row of rows){if(row.slice(0,dim).every(a=>a.every(x=>x===0n))){if(sign(row[dim])>=0)return false;continue}row=normalize(row);let key=row.map(r=>r.join(",")).join(";");if(!dups.has(key)){dups.add(key);clean.push(row)}}if(dim===0)return true;
let best=-1,bscore=1e9,parts;for(let k=0;k<dim;k++){let pos=[],neg=[],zero=[];for(let r of clean){let s=sign(r[k]);(s>0?pos:s<0?neg:zero).push(r)}let score=pos.length*neg.length+zero.length;if(score<bscore){best=k;bscore=score;parts=[pos,neg,zero]}}let [P,N,O]=parts,newrows=O.map(r=>r.filter((_,i)=>i!==best));for(let x of P)for(let y of N){let u=x[best],v=neg(y[best]);newrows.push(x.map((a,i)=>add(mul(a,v),mul(y[i],u))).filter((_,i)=>i!==best))}return feasible(newrows,dim-1)}
let labels=new Set(),cells=0;for(let mask=0;mask<16;mask++){let s=Array.from({length:4},(_,i)=>(mask>>i&1)?-1:1),delta=s[0]<0?[1,-s[1],-s[2],-s[3]]:[0,0,0,0],base=[];for(let k=0;k<4;k++){base.push([...Array.from({length:4},(_,i)=>mk(i===k?-1:0)),Z()]);base.push([...Array.from({length:4},(_,i)=>mk(i===k?1:0)),mk(-1)])}base.push([one,one,one,one,mk(-2)]);for(let l of candidates){let shift=Y.map((r,j)=>add(dot(r,delta.map(x=>mk(x))),B[j].reduce((z,x,k)=>add(z,scale(x,l[k])),Z()))),rows=base.slice();for(let j=0;j<4;j++){let coeff=Y[j].map((x,i)=>scale(x,s[i]));rows.push([...coeff,sub(shift[j],add(p[j],mk(den)))]);rows.push([...coeff.map(neg),sub(p[j],shift[j])])}if(feasible(rows,4)){cells++;let label=[l[0],delta[0],...delta.slice(1).map((x,i)=>x+2*l[i+1])].join(",");labels.add(label);}}}
return {pin,den,candidates:candidates.length,cells,labels:[...labels],checks,calls}}
console.log(run([210,107,20,-170],512));
```

The numerical placement search preceding this certificate used the Minkowski difference of half the 24-cell and the target cube; each candidate displacement changes its inclusion only on a support hyperplane. This converts the local orthant geometry to one fixed arrangement, akin to the older (0,4,5,9) torus toothpick carriers. The certificate is independent of the numerical search and establishes the stated 28-piece bound.
