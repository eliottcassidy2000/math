# In a zero-driven integer strip the fourth column cannot double the period

Use [Hardy's neutral-run compression](hardy_gilbreath_neutral_run_compression_20261213.md) and the [already-binary Pascal period](https://github.com/eliottcassidy2000/math/commit/27122652d0329f3eefaabfe135035b8915b92f1f). The following is about uncensored **integer** phases before or without cooling. Columns are counted from the zero boundary. Write T_b(x)=|x−b|.

**Proved for every cap:** with zero boundary the largest least periods at widths 1,2,3,4,5 are respectively 1,2,4,4,8 (assuming cap at least 1). At width 6 the largest is 16 for cap≥8, and exact finite replay excludes 16 for caps ≤7. For cap 5 and width 4, the sharp neutral-run replacement length is **12**, not just the general sufficient bound 42. A width-six integer orbit of period 16 has parity period 4 even though its overall gcd is 1.

## Why column four cannot double

The first column is a fixed a. The second eventually alternates b and c=a−b; take the time phase so b≤c. If the first three columns have period dividing 2, the general isometry argument already bounds the four-column period by 4. Only the case of a genuine four-cycle in the third column needs a new argument.

Over the two ticks driven by b,c the third column has map
```
F(x) = c−b+x   for x≤b,
       a−x     for b≤x≤a,
       x−a     for x≥a.
```
For a two-cycle x≠y, equality of the distance before and after F forces the interval between x and y to lie in a single affine arm. The orbit swaps its two endpoints, so this must be the descending arm. Consequently x,y∈[b,c] and y=a−x. Writing p=x−b and q=c−x, the four successive third-column values at the selected phase are (b+p,p,b+q,q).

The full-period map of the fourth column is G_q∘G_p, where G_p=T_p∘T_(b+p). If b>0 each G equals x↦b−x on [0,b]; it maps every x>b to a strictly smaller value. This follows directly by splitting x at b, b+p, and b+2p. Thus on [0,b] the composition is the identity and above b it strictly decreases until it enters that interval. If b=0, each G becomes T_p² and is pointwise at most x, also ruling out any nontrivial cycle of the composition. In neither case does the next column double the period from four to eight. This resolves the possibility missed by the generic 1-Lipschitz cycle lemma; it uses the exact integer amplitudes in paired order.

The binary strip with initial state (1,0,…,0) reaches the claimed low-width period maxima by Pascal inversion: the kth column reads binom(t,k−1) mod 2 and the triangular step is I plus a nilpotent shift. In particular its full period is the least power of two at least the width. The fourth-column no-doubling theorem gives the matching upper bound through width five (and 16 at width six).

## Sharp finite compression and the parity-hidden cycle

For a deterministic drive beginning in a fixed state, zero-run lengths visit a transient of length μ and an eventual cycle of length λ. Each reachable state is first visited at an index between 0 and μ+λ−1 and every index in that range first visits a distinct state. Thus the longest shortest replacement over all initial states is exactly max(μ+λ−1); no optimisation over continuations is required.

At H=5 and width 4, exhaustive evaluation of 6^4=1296 states gives the exact maximum 12. The state (5,4,5,0) attains it with μ=9 and λ=4. At width 6 the state (8,0,0,7,2,0) closes exactly at time 16, but its mod-two image (0,0,0,1,0,0) closes at time 4. Its gcd is 1. That is an explicit integer phase hidden by the binary chart, and shows the upper bound 16 is attained for every cap H≥8. All caps ≤7 are contained in the cap-7 census of 8^6 states, whose largest period is 8. The word (8,8,0,7,5,2) is the next state of the long cycle, so the effect survives a shift of the chosen time phase.

## Replay

```js
const F=a=>a.map((x,i)=>Math.abs(x-(a[i-1]??0)));
function orbit(a){
 const seen=new Map();let t=0;
 while(!seen.has(a.join(","))){seen.set(a.join(","),t++);a=F(a);}
 const m=seen.get(a.join(","));
 return [m,t-m];
}
const val=(H,r)=>{const b=H+1,N=b**r,f=new Int32Array(N),mu=new Int32Array(N),period=new Int32Array(N),mark=new Int32Array(N),index=new Int32Array(N);
 for(let s=0;s<N;s++){let x=s,y=0,m=1,l=0;for(let j=0;j<r;j++){const z=x%b;x=(x-z)/b;y+=m*Math.abs(z-l);l=z;m*=b;}f[s]=y;}
 let R=0,P=0;
 for(let s=0;s<N;s++){
  if(period[s])continue;
  let a=[],x=s;
  while(!period[x]&&mark[x]!==s+1){mark[x]=s+1;index[x]=a.length;a.push(x);x=f[x];}
  if(!period[x]){const j=index[x],p=a.length-j;for(let i=j;i<a.length;i++)period[a[i]]=p;a.length=j;}
  while(a.length){const y=a.pop();mu[y]=1+mu[f[y]];period[y]=period[f[y]];}
 }
 for(let s=0;s<N;s++){R=Math.max(R,mu[s]+period[s]-1);P=Math.max(P,period[s]);}
 return [R,P];
};
if(val(5,4).join()!=="12,4"||orbit([5,4,5,0]).join()!=="9,4")throw Error("compression");
if(val(7,6)[1]!==8||orbit([8,0,0,7,2,0]).join()!=="0,16"||orbit([0,0,0,1,0,0]).join()!=="0,4")throw Error("integer clock");
```
