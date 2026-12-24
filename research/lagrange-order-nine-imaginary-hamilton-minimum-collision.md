# The sharp imaginary minimum does not select the order-nine Hamilton maximizer

The [strong reversed rankings](https://github.com/eliottcassidy2000/each-problem/commit/e4f469735f32454e1a3b322aa573ef0f748c8957) left the global question open. The [archived n=9 script](https://github.com/eliottcassidy2000/math/blob/34404b0ebd644ea9ada40decd39066954fa54c3b/04-computation/W_half_i_n9.py) sampled tournaments and all circulants; it did not check all classes. Here is an exhaustive finite answer: the unique order-nine Hamilton maximizer minimizes |W(i/2)|, but **another class attains the same sharp lower bound with 54 fewer Hamilton paths**. The competitor is itself regular. So even restricting to the regular score class does not make the sharp minimum sufficient.

## Exact all-class extrema

| Order | Classes | Maximum H | Minimum abs W(i/2) | H of minimizing classes | Number of H-maximizing classes |
|---:|---:|---:|---:|---|---:|
| 3 | 2 | 3 | 0 | 3 | 1 |
| 5 | 12 | 15 | 0 | 15 | 2 |
| 7 | 456 | 189 | 0 | 189 | 1 |
| 9 | 191,536 | 3357 | 342 | 3303, 3357 | 1 |

The two order-nine minimizers in the replay's canonical colex code are 169437410 and 305424612, respectively. The latter is the circulant with steps {1,2,3,5}. For an explicit independent representation, row i of each list is a binary outneighbor mask with bit j denoting i→j:

    169437410: [480,449,275,135,75,30,300,116,184]
    305424612: [480,401,323,135,45,270,58,116,216]

The unequal path counts are not numerical rounding or a sign symmetry. With B_j the weighted odd-cycle packing counts at defect j, the first board has (1,60,768,2012,462), and the maximizer has (1,60,768,2030,498). Their difference is 18 at grade 3 and 36 at grade 4. At n=9 the tangent weights on those grades are −2 and +1, hence exact cancellation. At H evaluation both weights are +1, giving the gap 54. The second replay obtains these profiles by independently counting the simple odd cycles on each support and doing a disjoint packing recurrence. Both orientations are regular, hence strong.

At order five, even necessity fails: the nonregular H-maximizer with colex code 40 has W=6, whereas the regular H-maximizer code 76 has W=0. Moreover in this specific colex convention the boards 40 and 41 are both strong and differ in one arc; their (H,W) are (15,6) and (13,4). This is the first possible odd order for even a reversed pair, since order three gives only (1,−2) and (3,0).

## Exhaustive method

Generate each order by adjoining a new vertex to the previous representatives. Retain possible extensions where the new vertex has minimum outdegree in the resultant board. This does not miss a class: delete any minimum-degree vertex in that class, relabel the remainder to its representative, then add it back. For canonicalization, sort vertices by increasing outdegree, then minimize the colex adjacency code over permutations within ties. Prefix comparison prunes a permutation only when every completion has code at least the current best. This is an exact canonical representative, not a score-sequence surrogate. The total class counts at orders one through nine are 1,1,2,4,12,56,456,6880,191536.

Evaluate H by ordinary subset path DP, and W(i/2) by Gaussian-integer path DP with edge weights ±1+i, then divide by 2^(n−1). All arithmetic in the census fits its indicated exact integer range. No conclusion for orders beyond nine follows from this exact finite test.

```js
(() => {
const pc=Array.from({length:512},(_,s)=>s.toString(2).replace(/0/g,"").length);
function canon(A){
 const n=A.length,M=(1<<n)-1,deg=A.map(z=>pc[z]),Ds=deg.slice().sort((a,b)=>a-b),D=Array(n).fill(0);
 for(let i=0;i<n;i++)D[deg[i]]|=1<<i;
 let best=Infinity,order=[];
 const scale=Array.from({length:n+1},(_,j)=>2**((n*(n-1)-j*(j-1))/2));
 function rec(s,k,p){
 if(!s){best=p;return;}
 for(let z=s&D[Ds[k]];z;z&=z-1){
 const i=31-Math.clz32(z&-z);let q=p;
 for(let j=0;j<k;j++)q=2*q+(A[order[j]]>>i&1);
 if(q*scale[k+1]<best){order[k]=i;rec(s^(1<<i),k+1,q);}
 }}
 rec(M,0,0);return best;
}
function uncode(n,m){
 const A=Array(n).fill(0);for(let i=n-1;i>=1;i--)for(let j=i-1;j>=0;j--){
 if(m%2)A[j]|=1<<i;else A[i]|=1<<j;m=Math.floor(m/2);}
 return A;
}
function grow(R,n){
 let S=new Set;
 for(const w of R){
 const A=uncode(n-1,w),d=A.map(z=>pc[z]),T=A.concat(0);
 for(let a=0;a<1<<(n-1);a++){
 let u=pc[a],valid=true;
 for(let i=0;i<n-1;i++)if(d[i]+1-(a>>i&1)<u){valid=false;break;}
 if(!valid)continue;
 for(let i=0;i<n-1;i++)T[i]=A[i]|((1-(a>>i&1))<<(n-1));
 T[n-1]=a;S.add(canon(T));
 }}
 return S;
}
function measure(A,H,X,Y){
 const n=A.length,N=1<<n,M=N-1;
 H.fill(0);X.fill(0);Y.fill(0);
 for(let i=0;i<n;i++)H[(1<<i)*n+i]=X[(1<<i)*n+i]=1;
 for(let s=1;s<=M;s++)for(let bits=s;bits;bits&=bits-1){const i=31-Math.clz32(bits&-bits),k=s*n+i,x=X[k],y=Y[k],h=H[k],row=A[i];
 for(let next=M^s;next;next&=next-1){const b=next&-next,j=31-Math.clz32(b),t=(s|b)*n+j;
 if(row&b){H[t]+=h;X[t]+=x-y;Y[t]+=x+y;}else{X[t]-=x+y;Y[t]+=x-y;}}}
 let h=0,x=0,y=0;for(let i=0;i<n;i++){h+=H[M*n+i];x+=X[M*n+i];y+=Y[M*n+i];}
 if(y!==0||x%2**(n-1))throw Error([n,h,x,y]);
 return [h,x/2**(n-1)];
}
let S=new Set([0]),reps=[1],results=[];
for(let n=2;n<=9;n++){
 S=grow(S,n);reps.push(S.size);
 if(n%2===0)continue;
 const H=new Int32Array(n*(1<<n)),X=new Int32Array(H.length),Y=new Int32Array(H.length);
 let max=0,min=Infinity,hitsH=[],hitsW=[],first=[],count=0;
 for(const mask of S){
 const A=uncode(n,mask),[h,w]=measure(A,H,X,Y);
 const pair=[mask,h,w,A.map(a=>pc[a])];
 if(h>max){max=h;hitsH=[pair];}else if(h===max)hitsH.push(pair);
 if(Math.abs(w)<min){min=Math.abs(w);hitsW=[pair];}else if(Math.abs(w)===min)hitsW.push(pair);
 count++;
 }
 results.push({n,count,max,min,hitsH,hitsW});
}
if(reps.join()!=="1,1,2,4,12,56,456,6880,191536")throw Error("coverage");
const nine=results.at(-1);
if(nine.max!==3357||nine.min!==342||nine.hitsH.length!==1||nine.hitsW.map(x=>x[1]).sort().join()!=="3303,3357")throw Error("extrema");
return {reps,results};
})()
```

```js
const gradeKit = (() => {
function unpack(n,m){
 const A=Array(n).fill(0);for(let i=n-1;i>=1;i--)for(let j=i-1;j>=0;j--){
 if(m%2)A[j]|=1<<i;else A[i]|=1<<j;m=Math.floor(m/2);}
 return A;
}
function grade(A){
 const n=A.length,N=1<<n, M=N-1, C=new Int32Array(N);
 const pop=s=>s.toString(2).replace(/0/g,"").length;
 for(let i=0;i<n;i++){
 function go(j,s,d){if(d>=3&&d%2&&(A[j]>>i&1))C[s]++;
 let r=A[j]&~s&~((1<<(i+1))-1);
 for(;r;r&=r-1){const b=r&-r;go(31-Math.clz32(b),s|b,d+1);}}
 go(i,1<<i,1);
 }
 const D=Array.from({length:N},()=>Array((n+1)>>1).fill(0));D[0][0]=1;
 for(let s=1;s<N;s++){
 const j=s&-s,R=s^j;
 D[s]=D[R].slice();
 for(let U=R;U;U=(U-1)&R){const c=C[U|j];if(!c)continue;const d=pop(U)/2,W=R^U;for(let h=d;h<D[s].length;h++)D[s][h]+=2*c*D[W][h-d];}
 }
 const B=D[M],t=[0,1,0,-2,0,16,0,-272,0,7936];
 return [B,B.reduce((a,b)=>a+b,0),B.reduce((a,b,j)=>a+b*t[n-2*j],0)];
}
return {unpack,grade};
})()
for (const m of [169437410,305424612]) console.log(m, gradeKit.grade(gradeKit.unpack(9,m)))
```
