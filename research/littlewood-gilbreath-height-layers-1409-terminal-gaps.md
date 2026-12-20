# Cooling in permanent height layers certifies 2,008 terminal gaps

Fix the actual odd-prime ancestry through 80,420,113. Every positive synthetic append is bounded by 8,192, with no parity assumptions. The [502-gap paired certificate](https://github.com/eliottcassidy2000/math/blob/1038afb752c28b256461ad433721bc2dd3831a05/research/erdos-gilbreath-paired-cooling-502-terminal-gaps.md) uses a hot predecessor by following its descending staircase. A different approach is to use permanent *intermediate caps*. It has no case split on the unknown input value and permits overlapping work on all columns.

At time t write x_j(t) for the j-th appended half-gap’s state. Let H_0=8192>H_1>…>H_s=1. To certify x_j≤H_l permanently, start when both its predecessor is permanently at most H_l and x_j is already permanently at most H_(l−1). Above H_l the update `|x_j−x_(j−1)|` is a subtraction; every 1 in the predecessor’s parity stream pays at least one unit. Below H_l both inputs are bounded by H_l, so it never leaves. Thus the exact [coupled Pascal charge oracle](https://github.com/eliottcassidy2000/math/blob/60262018c9204991cc5aa5668f6379ae91b75c4d/research/littlewood-gilbreath-exact-pascal-lanes-266-free-gaps.md) pays H_(l−1)−H_l charges after the later of the two predecessor times. Monotonicity of the charge count lets us use the earliest certified time at every site and level. There is no assumption that different worst-case windows have the same parity vector. The induction is over the two coordinates “site” and “height layer”; nothing waits for the entire row to cool before starting the next layer.

The left boundary is binary from depth 16, as in the earlier lane proofs. Once the last site is permanently binary before the old apex N=4,692,519, the [original prime-2 wall transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) applies without any appended parity reads. These certificates control synthetic bounded gaps for one earlier ancestry; they do not establish a Cramér-scale bound or prove the infinite conjecture.

## Finite result

| equally spaced drops (final cap 1) | certified width at cap 8192 | depth where the last site clears |
| ---: | ---: | ---: |
| 1 | 266 | 4,683,702 |
| 2 | 496 | 4,687,543 |
| 4 | 872 | 4,688,307 |
| 8 | 1,409 | 4,690,035 |
| 16 | **2,008** | **4,692,071** |

The eight drops ending at 7,168, 6,144, 5,120, 4,096, 3,072, 2,048, 1,024 and 1 pay 1,024 ones each except the last, which pays 1,023. The sixteen-layer plan takes 512 charges per layer, except 511 at the final layer. It finishes 448 steps before the old apex; the word-packed cross-check agrees on all four multi-layer widths. The eight-layer sequential-by-layer prefix lengths are 1,417, 1,416, 1,415, 1,413, 1,412, 1,411, 1,410 and 1,409. The table gives certified widths for these choices of intermediate caps, not upper bounds on nonlinear cooling.

## Exact replay

Use the following computation, which uses the same exact charge halving operator as the 266-gap proof. It loops over layers for convenience but starts every new window at its individual dependency time.

```js
const X=80420113,N=4692519,K=2200,B=8192,z=new Uint8Array((X>>1)+1);
z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
const E=new Uint8Array(N);let at=N,last=3,max=0;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){
 const gap=(p-last)/2;max=Math.max(max,gap);E[--at]=gap&1;last=p;
}
if(at||last!==X||max!==110)throw Error("anchor");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(i+2*h,N);j++)E[j]^=E[j-h];
function layer(prev,quota){
 let W=0n,t=0;const keep=(1n<<BigInt(K))-1n, steps=[];
 const adv=()=>{W=(W^(W<<1n)^BigInt(E[t]))&keep;t++};
 for(let j=0;j<prev.length&&t<N;j++){
  const ready=Math.max(16,prev[j]);
  while(t<ready)adv();if(t===N)break;
  let R=1<<Math.ceil(Math.log2(Math.max(1,j))),f=j,n=R,levels=[];
  while(n>1){levels.push({a:new Int32Array(n),b:new Int32Array(n),m:n>>1,free:f>(n>>1)});
   if(f>(n>>1))f-=n>>1;n>>=1}
  levels.push({a:new Int32Array(1),b:new Int32Array(1)});
  let A0=levels.at(-1),out=0,mask=j?1n<<BigInt(j-1):0n;
  while(out<quota&&t<N){
   if(!j)out+=E[t];
   else {
     let lane=t&(R-1),L=levels[0];(W&mask?L.a:L.b)[lane]++;
     for(let k=0;k+1<levels.length;k++){
       let {a,b,m,free}=levels[k],i=lane&(m-1),q=i+m,U=levels[k+1];
       if(free){U.a[i]=Math.min(a[i]+a[q],b[i]+b[q]);U.b[i]=Math.min(a[i]+b[q],b[i]+a[q]);}
       else {U.a[i]=a[i]+a[q];U.b[i]=b[i]+b[q];}lane=i;
     }
     out=f?Math.min(A0.a[0],A0.b[0]):A0.a[0];
   }
   adv();
  }
  if(out<quota)break; steps.push(t);
 }
 return steps;
}
for(let [k,width,time] of [[2,496,4687543],[4,872,4688307],[8,1409,4690035],[16,2008,4692071]]){
 let P=new Int32Array(K);
 for(let j=1;j<=k;j++)P=layer(P,8192/k-(j===k?1:0));
 if(P.length!==width||P.at(-1)!==time)throw Error([k,P.length,P.at(-1)]);
}
```
