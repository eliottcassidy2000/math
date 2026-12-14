# The best progressive Pascal reveal depends on the erasure budget

[Hadamard's actual 35-lane certificate](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) at prime 84,047 and [Kaczynski's inverse-column erasure formula](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) give exact scores for the final transcript. Here the task is different: choose a reveal order that keeps every prefix saturated *before* erasure and gives the best possible surviving guarantee after one or two losses. The optimizations for the two loss budgets are individually nestable but **not jointly nestable** on the published set.

Scope: all orders of the *same* 35-lane read bank, unread inputs unrestricted. This does not optimize over different read banks or repair plans and does not change the wall.

## Restrict the existing inverse, do not recompute the fibers

Before loss, a prefix R of a saturated progressive order is a lower ideal of the 35-lane inclusion poset Q. For u in R, the inverse-zeta column for erasing lane u is the full Q-column restricted to R: each row in R is determined solely by its predecessors, all of which remain in R. This is a restriction of **parity coordinates**, not an identification of individual output cells.

For r in {1,2}, let G_r(R) be the least surviving paid weight against at most r erased read lanes. With a column v_u stored as a 35-bit mask, this gives exactly

    G_1(R)=|R|−max_{u∈R} wt(v_u & R),
    G_2(R)=|R|−max(max_{u∈R} wt(v_u & R),
                    max_{u≠v∈R} wt((v_u XOR v_v) & R)).

The empty maximum is zero. Each formula minimizes over all completions and all allowed erasures; it is not just a comparison of likely damage.

## Prefix optima and their first failure to glue

For a size t let b_r(t)=max_{|R|=t} G_r(R) over the lower ideals. An ordering is optimal for r if its size-t prefix passes this test at every t. The exact census is:

* There are **7,680** orders optimal at every prefix for one erasure.
* There are **73,096,396,800** orders optimal at every prefix for two erasures.
* No order is optimal at every prefix for **both**. Both valuations can be kept optimal through nine reads, but the first joint order obstruction is at read **10**. In isolation, size ten still has two ideals that attain both maxima.

Indeed the unique size-eight ideal optimal for both is
`{40,56,104,120,168,184,248,252}`.
The two size-ten ideals optimal for both are
`{40,41,56,57,104,120,168,184,185,248}` and
`{40,41,56,57,168,184,185,296,312,313}`.
Neither contains 252. Size nine does not introduce an earlier obstruction. This separates nonnesting from an ordinary two-objective conflict at a single size: the first size at which no joint optimum exists even without a prefix condition is **13**.

If the loss budget is not known beforehand, use the maximum shortfall from either b_1(t) or b_2(t), over all prefix sizes. Its exact minimax value is **one paid output**, with **20,024,993,280** reveal orders attaining that bound. Thus a single robust order exists within one of both separate best guarantees at *every* read, but none matches them all. For example, one such order is:

    40,41,42,56,57,168,184,185,104,120,248,249,252,253,296,312,313,
    504,505,508,58,106,170,186,187,122,250,251,254,255,506,507,509,510,511.

This is a different optimization than [repairing a lost lane](https://github.com/eliottcassidy2000/abstract-structures/blob/8df27ddf0c60c7ebe8bfabe0b55f7f9d7abd9014/cards/marked-ray-escape/pascal-optimal-lane-single-exchange.md) or [improving the final paid total](https://github.com/eliottcassidy2000/math/blob/793c8dd5f7d7ab78246ade389f22718a6f9ad928/research/gilbreath_pascal_optimal_read_refinement_37_paid_with_38_lanes_20261214.md). The dependence on order is an exact example of [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): compatible optimal endpoints do not guarantee a path of optimal prefixes.

## Exact replay

Enumerate only lower ideals by adding lanes whose predecessors have been read. For a tolerance k, retain a state only when both requested shortfalls are at most k and add path counts along allowed edges. This second counting pass is important: minimizing an accumulated maximum before counting can discard paths that have the same final tolerance.

~~~js

const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const n=Q.length,bit=Q.map((_,i)=>1n<<BigInt(i)),sub=(a,b)=>(a&b)===a,req=Q.map((u,j)=>Q.reduce((m,v,i)=>i!==j&&sub(v,u)?m|bit[i]:m,0n));
const pc=(x)=>{let k=0;for(;x;x&=x-1n)k++;return k;};
const cols=Q.map((_,i)=>{let z=0n;for(let j=0;j<n;j++)if((+(i===j)^ (pc(z&req[j])&1)))z|=bit[j];return z;});
const ideals=[new Set([0n])], gains=new Map, full=(1n<<BigInt(n))-1n;
for(let k=0;k<=n;k++){
 const next=new Set;
 for(const S of ideals[k]){
   const u=cols.filter((_,i)=>S&bit[i]).map(z=>z&S);
   let loss1=0,loss2=0;
   for(let i=0;i<u.length;i++){loss1=Math.max(loss1,pc(u[i]));for(let j=0;j<i;j++)loss2=Math.max(loss2,pc(u[i]^u[j]));}
   gains.set(S,[k-loss1,k-Math.max(loss1,loss2)]);
   for(let i=0;i<n;i++)if(!(S&bit[i])&&(S&req[i])===req[i])next.add(S|bit[i]);
 }if(k<n)ideals.push(next);
}
const best=ideals.map(L=>[0,1].map(j=>Math.max(...[...L].map(S=>gains.get(S)[j]))));
function solve(js){
 let paths=new Map([[0n,{r:0,count:1n,prev:null,i:-1}]]),first=null;
 for(let k=1;k<=n;k++){
  let next=new Map;for(const [S,v] of paths)for(let i=0;i<n;i++)if(!(S&bit[i])&&(S&req[i])===req[i]){
    const R=S|bit[i],old=next.get(R);const rho=Math.max(v.r,...js.map(j=>best[k][j]-gains.get(R)[j]));
    if(!old||rho<old.r)next.set(R,{r:rho,count:v.count,prev:v,i});
    else if(rho===old.r)old.count+=v.count;
  }paths=next;if(first===null&&![...paths.values()].some(v=>v.r===0))first=k;
 }
 const end=paths.get(full), [r,count]=[end.r,String(end.count)];let P=[],v=end;
 while(v.prev){P.push(Q[v.i]);v=v.prev;}P.reverse();
 const walk=[0];let S=0n;for(let j=0;j<P.length;j++){S|=bit[Q.indexOf(P[j])];walk.push(Math.max(...js.map(i=>best[j+1][i]-gains.get(S)[i])));}
 return {first,r,count,P,walk};
}

function countTol(js,tol){
 let paths=new Map([[0n,1n]],);
 for(let k=1;k<=n;k++){
   const next=new Map;
   for(const [S,w] of paths)for(let i=0;i<n;i++)if(!(S&bit[i])&&(S&req[i])===req[i]){
     const R=S|bit[i];if(js.some(j=>best[k][j]-gains.get(R)[j]>tol))continue;
     next.set(R,(next.get(R)||0n)+w);
   }paths=next;
 }
 return String(paths.get(full)||0n);
}
const missed=ideals.map((L,k)=>[...L].filter(S=>best[k].every((b,j)=>gains.get(S)[j]===b)).length);

const one=countTol([0],0),two=countTol([1],0),both=countTol([0,1],0),close=countTol([0,1],1),joint=solve([0,1]);
if(gains.size!==2502||one!=="7680"||two!=="73096396800"||both!=="0"||
   close!=="20024993280"||joint.first!==10||joint.r!==1||missed.indexOf(0)!==13)throw Error("ideal census");
console.log({one,two,both,close,joint});
~~~
