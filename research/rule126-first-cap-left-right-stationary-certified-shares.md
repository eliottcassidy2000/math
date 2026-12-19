# Separate stationary reserves on the two sides of the Rule 126 first cap

[Euler's component factorization](https://github.com/eliottcassidy2000/math/blob/fcb917480a6d6af2921cd2acc6b864a0a8c12e02/research/euler-rule126-first-cap-stationary-component-factorization.md) says that the tight-window union separates the first-cap stationary reserve into left and right components. The [38-bit localization](https://github.com/eliottcassidy2000/math/blob/1b9b37d5130f8b5f07dc5fe8fa4708f520992f5e/research/rule126-first-cap-tight-window-localization.md) makes it possible to certify both component values without determining a unique tight start. All fractions below are fractions of **all** crossing triples, not fractions conditional on a side.

| Region | Certified range for its optimal stationary share | Certified available common share |
|---|---:|---:|
| Left of all tight windows | 21.74669%–21.76609% | 24.79867%–24.80588% |
| Right of all tight windows | 45.09785%–45.10012% | 50.51564%–50.52428% |
| Sum of the two optima | **66.84454%–66.86621%** | |

The optimum ranges use 2^18 bins and the common-mass ranges use 2^14 bins. Exact quadratic numerators are checked in the replay.

Forbidding the tight interval does not by itself solve the endpoint problem: the other windows still force additional losses on **both** sides, exceeding 3.03 and 5.41 percentage points of total mass, respectively. The two sides have almost the same physical width, yet the right side supplies more than twice as much optimal stationary mass.

## How to certify a single side

Use the [Perron limit CDFs](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) and the same one-sided shortest-path graphs as in the first-cap total-mass certificate. For scale N and cap bracket b_L,b_U put l=floor(N b_L), h=ceil(N b_U). Write A(i),B(i) for exclusive cumulative bin masses. The upper graph gives an interval of bins [i,i+h) capacity B(min(N,i+h))−A(i). The lower graph gives [i,i+h+1) the conservative capacity max(0,B(min(N,i+l))−A(i+1)); zero capacity is safe whenever the lower estimate of slack is negative, since the actual cap is feasible. Clamp to the right endpoint of the panel. On homogeneous-sign bins use the exact common mass, and on other bins use zero in the lower graph and the smaller of the two bin masses in the upper graph.

For the left lower graph allow only bins wholly left of the **smallest** possible tight start; for its upper graph include every bin touching the region left of the **largest** possible tight start. For the right use the largest and smallest possible tight end, respectively. Keep the original A and B across the whole panel in all four comparisons. Only stationary capacity is restricted to the chosen component, not the moving marginals. Sum lower bounds and upper bounds separately by the proven component factorization. The available common masses themselves are bracketed by summing these same capacities.

## Replay

Use the Perron setup from the linked limit note up to (not including) the line starting `let U=[cross]`. Then run the patch below. It compares exact elements of Q(sqrt(17)), all in common units, and applies no finite-width extrapolation.

~~~js

const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d], zero=[0n,0n];
const ns=2**38, lb=38356607939,ub=38356607940,leftBound=117958950365,rightBound=117958950368;
function signType(state,b){
 if(state===""&&b===1)return "1";
 if(state==="1"&&b===1)return "1";
 if(state===""&&b===0)return "+";
 if(state==="+"||state==="-")return state;
 const p=state+b;return p.length<4?p:p==="1011"?"+":"-";
}
function run(k,capacity=false){
 const N=2**k, u=2**(38-k), l=Math.floor(lb/u),h=Math.ceil(ub/u);
 const A=[],B=[],cert=[];
 function go(x,y,phase,n){if(!n){A.push(sum(x));B.push(sum(y));cert.push(phase==="+"||phase==="-");return;}
  for(let i=0;i<2;i++)go(T(x,i),T(y,i),signType(phase,i),n-1);
 }
 go(cross,panel,"",k);
 const a=[zero],b=[zero];
 for(let i=0;i<N;i++){a.push(add(a[i],A[i]));b.push(add(b[i],B[i]));}
 const m=A.map((x,i)=>sign(sub(x,B[i]))<=0?x:B[i]);
 const U=[m.map((x,i)=>i*u<rightBound?x:zero),m.map((x,i)=>(i+1)*u>leftBound+lb?x:zero)];
 const K=[m.map((x,i)=>(i+1)*u<=leftBound&&cert[i]?x:zero),m.map((x,i)=>i*u>=rightBound+ub&&cert[i]?x:zero)];
 function opt(low,side){
  const cap=low?K[side]:U[side], v=Array(N+1),heap=[[zero,0]];v[0]=zero;
  const cmp=(a,b)=>sign(sub(a[0],b[0]));
  function push(x){let i=heap.length;heap.push(x);while(i){let p=(i-1)>>1;if(cmp(heap[p],x)<=0)break;heap[i]=heap[p];i=p;}heap[i]=x;}
  function pop(){const z=heap[0],x=heap.pop();if(heap.length){let i=0;for(;;){let j=2*i+1;if(j>=heap.length)break;if(j+1<heap.length&&cmp(heap[j+1],heap[j])<0)j++;if(cmp(heap[j],x)>=0)break;heap[i]=heap[j];i=j;}heap[i]=x;}return z;}
  function upd(i,c){if(!v[i]||sign(sub(c,v[i]))<0){v[i]=c;push([c,i]);}}
  while(heap.length){const [w,i]=pop();if(sign(sub(w,v[i])))continue;if(i===N)return w;
   if(i)upd(i-1,w);upd(i+1,add(w,cap[i]));
   const j=Math.min(N,i+h+(low?1:0));
   if(j>i){const q=low?sub(b[Math.min(N,i+l)],a[i+1]):sub(b[j],a[i]);
    if(!low&&sign(q)<0)throw Error("upper infeasible");
    upd(j,add(w,sign(q)<0?zero:q));}
  }
 }
 const out=capacity?[K[0].reduce(add,zero),U[0].reduce(add,zero),K[1].reduce(add,zero),U[1].reduce(add,zero),a[N]]:[opt(true,0),opt(false,0),opt(true,1),opt(false,1),a[N]];
 const val=z=>Number(z[0])+Math.sqrt(17)*Number(z[1]);
 return {out:out.map(v=>v.map(String)),z:out.slice(0,4).map(x=>val(x)/val(a[N]))};
}

const actual=run(18).out, capacity=run(14,true).out;
if(JSON.stringify(actual)!==JSON.stringify([["7397468616","1793150880"],["7401969608","1795258520"],["15336608592","3719597240"],["15337151520","3719838400"],["34007052196","8247921660"]])||
   JSON.stringify(capacity)!==JSON.stringify([["52415148","12711556"],["52422720","12717096"],["106766456","25894968"],["106779388","25900684"],["211354468","51260988"]]))
 throw Error("component statistics changed");

~~~

This is a continuum endpoint calculation for Rule 126 only.
