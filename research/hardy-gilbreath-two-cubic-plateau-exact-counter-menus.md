# Exact facing-counter menus for two cubic marks

[Cauchy's one-cubic counter spectrum](https://github.com/eliottcassidy2000/math/blob/6f1900d24e78c2658c42c94c9e6e357801c005e1/research/cauchy-gilbreath-one-cubic-plateau-counter-spectrum.md) extends the quadratic rank screen for a known dyadic binary plateau. Allow exactly two distinct marks that omit three named coordinates and any marks that omit at most two, but none with larger omissions. The opposite counter is the weight of the sum of two cubic monomials plus an arbitrary quadratic over F2. The exact menu depends on how many omitted coordinates they share, not just the number of cubic marks.

## Exact all-width table

Let h be the number of variables in the union of the cubic supports; h=4,5,6. Put k=m−h. For every outside quadratic rank 2r≤k and active affine slice of codimension c≤min(h,k−2r), multiply the listed magnitude by 2^(k−r). Take either sign, and allow zero separately if k−2r>0 (an empty active slice). The resulting numbers I give counts W=(2^m−I)/2. A common-variable invertible linear change in the overlap-two case reduces the table to one cubic on three variables, so use h=3 in that row.

| Cubic overlap | h after reduction | Magnitude lists from codimension 0 up to h |
|---|---:|---|
| Two variables | 3 | {2,6}; {0,2,4}; {0,2}; {1} |
| One variable | 5 | {0,4,8,12,16,20}; {0,4,8,12,16}; {0,2,4,6,8}; {0,2,4}; {0,2}; {1} |
| Disjoint | 6 | {4,12,20,28,36}; {0,4,8,12,16,20,24}; {0,4,8,12,16}; {0,2,4,6,8}; {0,2,4}; {0,2}; {1} |

At m=5 with overlap one, the weights are exactly the even integers 6 through 26. At m=6 with disjoint marks, they are 14,18,22,26,30,34,38,42,46,50. The disjoint row at codimension zero uses an exhaustive finite proof over 2^22 quadratics, supplied below; all other entries follow from the slice argument and rank calculations.

## Proof

Integrate the remaining k variables by the same quadratic-radical argument as Cauchy. The outside polar rank is constant across slices; the radical conditions make the active slices an arbitrary affine space S of codimension c, or empty if the radical is nonzero. On S the only new phase after completing the square is quadratic, and the original quadratic in the h marked variables can absorb it. A linear change of coordinates preserves arbitrary quadratic perturbations and changes the cubic top part by the corresponding alternating 3-form (repeated variables lower the degree on the Boolean cube).

* **Overlap two.** The sum x₁x₂x₃+x₁x₂x₄ equals x₁x₂(x₃+x₄). Replace x₃ by x₃+x₄, leaving one cubic.
* **Overlap one on the full five variables.** The cubic is x₁(x₂x₃+x₄x₅). Slice on x₁. The two remaining quadratic polar forms differ by a nondegenerate form on four variables. Their ranks are 0,2,4; if one has rank 0 the other has rank 4. Free linear and constant terms in the two slices may be supplied independently. A rank 0,2,4 form has Walsh magnitudes respectively {0,16}, {0,8}, {4} with either sign. The rank pairs (0,4) and (2,2) occur (take zero, or one of the two hyperbolic pairs), and already generate the entire list {0,4,8,12,16,20}. Other possible rank pairs add no heights.
* **Overlap one on proper affine slices.** In dimensions four and three the restricted cubic top part is zero or a single cubic up to a linear change (a nonzero alternating 3-form in dimension at most four is decomposable). Both occur, by setting the shared variable to zero or retaining just the first cubic's variables, extending freely to dimension four if needed. Dimension at most two has no cubic. Combine the quadratic and one-cubic menus.
* **Disjoint on a hyperplane.** Restrict the six independent linear forms to the five-dimensional affine slice. Its normal within their span either belongs to one triple's linear span, killing exactly that cubic, or belongs to neither. In the latter case the two triples survive with a common one-dimensional span and give the overlap-one model. Both types occur. The quadratic-only model is impossible at codimension one: the normal cannot belong to both disjoint spans; and when both survive their images span five dimensions, so their wedges cannot coincide. At codimensions two and three both quadratic-only and one-cubic shapes are possible, by killing one variable of each cubic, or retaining three variables of one cubic. Dimensions at most two again have no cubic.
* **Disjoint on all six marked variables.** Exhaust the 22 coefficients of an arbitrary quadratic (constant, six linear, fifteen pairs) in Gray order. Toggle one 64-bit truth mask at each step. The exact absolute imbalances are 4,12,20,28,36. This is only a six-variable computation, independent of the ambient plateau width.

## Actual consecutive-prime seams

At start 28,517, the complete interval ends at 28,687. At normalized depth five its output is
```
5 | 0,0,1,0,1,1,1,0,0,0,0,0,1,1,1,1 | 3 .
```
There are exactly two cubic marks (left-transform indices 2 and 4, zero-based), with two omitted variables shared. The left count is 7 and the real right count 8. Every legal right count in the two-cubic menu gives apex 1; knowing only even parity falsely allows apex 3. The whole 24-prime interval was independently trial-divided, then replayed to this row.

Overlap one also occurs, e.g. at start 223,831, end 224,449, normalized depth 16 on 32 binary sites, with cubic marks 3 and 12, counts (10,12), exteriors (2,1), and apex 1. This second example shows the hypothesis occurs on a real tape, but parity happens to suffice for its particular exteriors. Neither example assumes these plateaux persist at the prime-2 wall.

## Exact replays

The first code compares the left and right transform on actual prime windows, with the table for the menu. The scan finds the first displayed overlap-two certification in the stated iteration order. The second code independently enumerates the full disjoint six-variable truth table bank. Also checked all 67,584 quadratic perturbations in the two smaller ambient cases.

```js

const pc=i=>{let k=0;for(;i;i&=i-1)k++;return k};
const fold=(z,h,k)=>{const q=Math.floor(z/h),e=z%h;return k<q?z-h*k:(k-q)%2?h-e:e};
function menu(m,overlap){
 const h=6-overlap,tab=overlap===2?[[2,6],[0,2,4],[0,2],[1]]:overlap===1?[[0,4,8,12,16,20],[0,4,8,12,16],[0,2,4,6,8],[0,2,4],[0,2],[1]]:[[4,12,20,28,36],[0,4,8,12,16,20,24],[0,4,8,12,16],[0,2,4,6,8],[0,2,4],[0,2],[1]];
 const k=m-h,N=2**m,W=new Set;
 for(let r=0;2*r<=k;r++){const scale=2**(k-r),q=k-2*r;
  for(let c=0;c<=Math.min(h,q);c++)for(const a of tab[c]){W.add((N+a*scale)/2);W.add((N-a*scale)/2);}
  if(q>0)W.add(N/2);
 }
 return [...W].sort((a,b)=>a-b);
}
function scan(N){
 const F=new Uint8Array(N+1);for(let d=2;d*d<=N;d++)if(!F[d])for(let q=d*d;q<=N;q+=d)F[q]=1;
 const p=[];for(let i=3;i<=N;i+=2)if(!F[i])p.push(i);
 let a=p.slice(1).map((v,i)=>(v-p[i])/2);
 const found={},count={}, zt=b=>{let c=b.slice();for(let j=1;j<c.length;j*=2)for(let k=0;k<c.length;k++)if(k&j)c[k]^=c[k^j];return c};
 for(let r=0;r<=42;r++){
  for(const m of [4,5,6]){
   const n=2**m;
   for(let i=0;i+n+1<a.length;i++){
    const z=a[i],w=a[i+n+1];if(!z||!w)continue;let h=0,b=[],ok=true;
    for(let j=1;j<=n;j++){const x=a[i+j];if(x){if(h&&h!==x){ok=false;break}h=x;}b.push(+!!x)}
    if(!ok||!h||Math.max(z,w)<=h)continue;
    const L=zt(b),K=zt(b.slice().reverse()),marks=[];
    for(let j=0;j<n;j++)if(L[j]&&m-pc(j)>=3)marks.push(j);
    if(marks.length!==2||marks.some(k=>m-pc(k)!==3))continue;
    const o=pc((n-1)^(marks[0]|marks[1]));if(o===0)continue;
    const A=L.reduce((s,v)=>s+v,0),B=K.reduce((s,v)=>s+v,0),allowed=menu(m,o);
    if(!allowed.includes(B))throw Error("menu");
    const D=fold(z,h,A),opts=allowed.filter(t=>(t&1)===(B&1)).map(t=>Math.abs(D-fold(w,h,t)));
    const broad=Array.from({length:n+1},(_,j)=>j).filter(t=>(t&1)===(B&1)).map(t=>Math.abs(D-fold(w,h,t)));
    const tag=m+":"+o;count[tag]=(count[tag]||0)+1;
    if(Math.max(...opts)<Math.max(...broad)&&!found[tag])found[tag]={r,m,o,p0:p[i],end:p[i+r+n+2],z,w,h,b,A,B,marks,opts:[...new Set(opts)].sort((x,y)=>x-y),broad:[...new Set(broad)].sort((x,y)=>x-y)};
   }
  }
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 }
 return {found,count};
}

const got=scan(250000);
if(got.found["4:2"].p0!==28517||got.found["4:2"].opts.join()!=="1"||got.found["4:2"].broad.join()!=="1,3")throw Error("prime seam");
```

```js

const pop=z=>{z=z-((z>>>1)&0x55555555);z=(z&0x33333333)+((z>>>2)&0x33333333);return (((z+(z>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const pc=pop;
const mask=s=>{let a=0,b=0;for(let i=0;i<64;i++)if((i&s)===s){if(i<32)a|=1<<i;else b|=1<<(i-32)}return [a,b]};
const Q=[];for(let j=0;j<64;j++)if(pc(j)<=2)Q.push(mask(j));const [a,b]=mask(7),[e,f]=mask(56);let x=a^e,y=b^f;const H=new Set;
for(let j=0;j<2**Q.length;j++){if(j){const [z,w]=Q[31-Math.clz32(j&-j)];x^=z;y^=w;}H.add(Math.abs(64-2*(pop(x)+pop(y))))}
if([...H].sort((a,b)=>a-b).join()!=="4,12,20,28,36")throw Error("disjoint spectrum");
```

The missing step for the leading-one argument remains an arithmetic supply of the capped, marked plateaux in the needed positions.
