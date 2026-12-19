# The first feasible Rule 126 bottleneck still keeps about two thirds stationary

The [continuous stationary–bottleneck frontier](https://github.com/eliottcassidy2000/math/blob/f57936c7488db05cef01604725245bbbea2d4323/research/rule126-stationary-bottleneck-continuous-limit-curve.md) has a well-defined value at its first feasible cap b₀, even though approaching this cap from finite grids can involve infeasible points. The following is a direct bound at the true continuum endpoint:

    0.6680506537… ≤ F(b₀) ≤ 0.6686710001… .

Thus the very first admissible bottleneck keeps **between 66.805% and 66.868% of all triples in place**. It is not a statement about rounding the cap down at each finite width. The certificate never needs to know which shifted prefix is exactly tight.

## One-sided interval construction at the true cap

Normalize both limit measures to total one. Use the [certified bottleneck bounds](https://github.com/eliottcassidy2000/math/blob/150689ae4a53f2d38217d08d837ae6694d232906/research/rule126-crossing-panel-bottleneck-all-scale-bracket.md) together with [the limit of the unconstrained bottleneck](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) to give

    b_L=73159/2^19 ≤ b₀ ≤ b_U=9145/2^16.

At a grid of mesh 1/N let A(i), B(i) be the source and target masses strictly before i/N. Let s_i denote stationary mass reserved in the entire i-th bin. Put l=floor(N b_L) and h=ceil(N b_U).

**Upper graph.** Collapse the real columns to their bin names. Any feasible transport now has bottleneck at most h. Its stationary reservations become stationary bin pairs. The exact finite cap-h solver with capacity min(source bin mass, target bin mass) therefore bounds F(b₀) from above. This capacity can overestimate genuinely common mass, which is safe for an upper bound.

**Lower graph.** Use the true smaller bin mass on any sign-homogeneous bin of the known crossing-minus-panel difference, and use zero on the few unresolved bins. This is a lower bound for the true common reserve available there. For x in bin i, the original prefix slack at b₀ satisfies

    B(x+b₀)−A(x) ≥ B(min(N,i+l))−A(i+1),

where saturation at the right endpoint is understood. Also, the entire interval (x,x+b₀] lies inside bins i through min(N−1,i+h). Require the sum of reservations on these bins to be at most

    max(0, B(min(N,i+l))−A(i+1)).

If the displayed lower estimate is negative, the constraint simply reserves zero in all bins that the window could meet. At the *actual* b₀ the original slack is nonnegative, so this zero reservation is safe. With a nonnegative estimate the imposed constraint directly certifies the true window inequality. Lift any feasible grid reservations back into their genuinely common measures within each bin. This proves the lower bound.

The two graphs use differences of cumulative reservations as before, so shortest-path distances give exact optima even for real-valued capacities. In the lower graph, a near-tight family leads to zero-reserve intervals, but other areas need not be discarded merely because we do not know the exact tight intervals.

## Certified grid value

At N=65,536, l=9144 and h=9145. In the common quadratic units of the Perron calculation, the lower bound, upper bound, and total are, respectively,

    1791556892 + 434254276 sqrt(17)
    1792739008 + 434774304 sqrt(17)
    2680959236 + 650228124 sqrt(17).

Divide each of the first two by the third. The comparisons, capacities, and distances below use exact pairs over the quadratic field. For the signed-bin rule, remove leading repeats of 1; prefix 0 has nonnegative signed surplus, and 1000,1001,1010,1011 have signs −,−,−,+ respectively, as in [the stationary-bottleneck proof](https://github.com/eliottcassidy2000/math/blob/1615412e6e51593eda3f10e31f3e7b0fcdb3dc02/research/hadamard-rule126-stationary-bottleneck-limit.md).

## Exact replay

Use the JavaScript in [the unconstrained bottleneck limit](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to but excluding the line starting `let U=[cross]`. This supplies the positive Perron row, exact sign comparator, transitions, and both terminal vectors. Append:

~~~js
const add=([a,b],[c,d])=>[a+c,b+d], sub=([a,b],[c,d])=>[a-c,b-d],sgn=x=>sign(x),zero=[0n,0n];
function rootSign(i,k){let s=i.toString(2).padStart(k,"0");while(s.startsWith("11"))s=s.slice(1);
 if(s[0]==="0")return 1;if(s.length<4)return 0;
 return s.slice(0,4)==="1011"?1:-1;
}
function run(k){
 let U=[cross],V=[panel];for(let j=0;j<k;j++){U=U.flatMap(v=>[T(v,0),T(v,1)]);V=V.flatMap(v=>[T(v,0),T(v,1)]);}
 const A=U.map(sum),B=V.map(sum),N=A.length,x=[zero],y=[zero];
 for(let i=0;i<N;i++){x.push(add(x[i],A[i]));y.push(add(y[i],B[i]));}
 const m=A.map((a,i)=>sgn(sub(a,B[i]))<=0?a:B[i]), ml=m.map((s,i)=>rootSign(i,k)===0?zero:s);
 const l=Math.floor(73159*N/524288),h=Math.ceil(9145*N/65536);
 function opt(useLow){
 const v=Array(N+1), heap=[[zero,0]];v[0]=zero;
 const cmp=(a,b)=>sgn(sub(a[0],b[0]));
 function push(x){let i=heap.length;heap.push(x);while(i){let p=(i-1)>>1;if(cmp(heap[p],x)<=0)break;heap[i]=heap[p];i=p;}heap[i]=x;}
 function pop(){const z=heap[0],x=heap.pop();if(heap.length){let i=0;for(;;){let j=2*i+1;if(j>=heap.length)break;if(j+1<heap.length&&cmp(heap[j+1],heap[j])<0)j++;if(cmp(heap[j],x)>=0)break;heap[i]=heap[j];i=j;}heap[i]=x;}return z;}
 function upd(i,c){if(!v[i]||sgn(sub(c,v[i]))<0){v[i]=c;push([c,i]);}}
 while(heap.length){const [w,i]=pop();if(sgn(sub(w,v[i])))continue;if(i===N)return w;
  if(i)upd(i-1,w);
  upd(i+1,add(w,(useLow?ml:m)[i]));
  const j=Math.min(N,i+h+(useLow?1:0));
  if(j>i){const a=useLow?sub(y[Math.min(N,i+l)],x[i+1]):sub(y[j],x[i]);
   if(!useLow&&sgn(a)<0)throw Error("upper infeasible");
   upd(j,add(w,sgn(a)<0?zero:a));}
 }
 }
 const P=opt(true),Q=opt(false),R=x[N];
 const val=z=>Number(z[0])+Math.sqrt(17)*Number(z[1]);
 return [k,l,h,P,Q,R,val(P)/val(R),val(Q)/val(R)];
}

const out=run(16);
if(out[3].join()!=="1791556892,434254276"||out[4].join()!=="1792739008,434774304"||
   out[5].join()!=="2680959236,650228124")throw Error("endpoint bracket");
~~~

The decimals summarize the exact quadratic ratios above. This is a continuum endpoint result for the public Rule 126 panel, not a Rule 30 prize.
