# The sharp positive safe-mass gap survives all four replacements of both thirteen-runner founders

2026-12-24. Complete the fourth-swap replay asked for after [Euclid's three-replacement proof](https://github.com/eliottcassidy2000/each-problem/commit/fd3b3a034b7d47adb3652ae47980eea8f8a5de31), independently of the later optimized root cutoffs.

**Theorem (exact all-height local classification).** From either founder A={1,...,13} or B={1,...,11,13,24}, replace up to four speeds by distinct positive integers, retaining 13 distinct speeds. Among all resulting sets, the only ones with zero strict safe measure at radius 1/14 are A and B. The smallest positive strict safe measure is exactly 1/1260, uniquely attained by W={1,...,11,13,36}. No global Lonely Runner or positive gap claim follows.

Use the exact analytic cutoff from [the positive two-swap hull proof](https://github.com/eliottcassidy2000/each-problem/commit/6f7241ddac4271d53ea3e7e844ae685590a8a4ab). For residual E with m remaining combs, a consecutive hull H containing residual mass w gives 7w−mH−7δ<=6m/(7r), where r is the smallest remaining speed. The sum of component inequalities also holds. At m=1, if the preliminary cap R<6/(7δ), every gap between consecutive bad teeth exceeds δ; the longest residual interval M must be covered up to δ by one tooth, so r<=1/[7(M−δ)] when M>δ. This upper-bounds only the smallest next speed, which is exactly what the ordered recursion chooses. Every feasible final set appears at least once by deleting exactly four old labels and reinserting any unchanged labels as needed. Neither a height limit nor an assumed all-runner theorem is used. The code explicitly checks no empty intermediate residuals and no infinite caps; consequently the finite recursion is exhaustive for strict safe mass <=δ=1/1260.

## Verified exact output

|founder|root cores|first choices|second choices|third choices|full replacements|infinite caps|empty intermediates|
|---|---:|---:|---:|---:|---:|---:|---:|
|A|715|26,114|227,835|449,401|145,801|0|0|
|B|715|29,314|263,634|522,447|113,407|0|0|

Maximal caps by remaining m=4,3,2,1 were 126,131,126,133 for both founders. Every positive champion representation (220 per founder) gives W and mass exactly δ. The only zero-mass sets are A,B. All arithmetic rational in BigInt. The combined full bank checks 259,208 terminal branches; repetition is intentional because removed labels can be reinserted. Every potentially better positive result was necessarily retained by the cutoff.

## Reproducible replay

This is Euclid's published rational kernel with the sole census change 3→4; credit to the previous analytic cutoff and replay. It is deliberately independent of the later faster [disjoint hull DP](https://github.com/eliottcassidy2000/each-problem/commit/ce01daa90fd61133dac9437274d1d61aaff1d1a2), [distinct-speed DP](https://github.com/eliottcassidy2000/each-problem/commit/cc9b8926c7a5a438832f15ff2eeb0e5cd54b096e), and [named global comb mass ceiling](https://github.com/eliottcassidy2000/math/commit/cafd3bd78cf6a3ce2651cdfb91b720921b4ea0b6).

```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a<0n?-a:a,b);return [a/g,b/g]}
function cmp(x,y){let z=x[0]*y[1]-y[0]*x[1];return z<0n?-1:z>0n?1:0}
function add(x,y){return Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1])}
function sub(x,y){return add(x,[-y[0],y[1]])}
function mul(x,y){return Q(x[0]*y[0],x[1]*y[1])}
function f(x){return Number(x[0])/Number(x[1])}
function str(x){return x.map(String).join('/')}
function teeth(v){let out=[];for(let j=0;j<=v;j++)out.push([Q(Math.max(0,14*j-1),14*v),Q(Math.min(14*v,14*j+1),14*v)]);return out}
function essential(V){let a=V.flatMap(teeth).sort((x,y)=>cmp(x[0],y[0]));let end=Q(0),E=[];for(let [l,r] of a){if(cmp(l,end)>0)E.push([end,l]);if(cmp(r,end)>0)end=r}if(cmp(end,Q(1))<0)E.push([end,Q(1)]);return E}
function len(E){return E.reduce((m,[l,r])=>add(m,sub(r,l)),Q(0))}
function rem(E,v){let D=teeth(v),out=[],j=0;for(let [l,r] of E){while(j<D.length&&cmp(D[j][1],l)<=0)j++;let k=j,x=l;while(k<D.length&&cmp(D[k][0],r)<0){let [a,b]=D[k++];if(cmp(a,x)>0)out.push([x,a]);if(cmp(b,x)>0)x=b;if(cmp(x,r)>=0)break}if(cmp(x,r)<0)out.push([x,r]);}return out}

const eps=Q(1,1260);
function maxQ(a,b){return cmp(a,b)>=0?a:b}
function cap(E,m,delta=eps){
 let w=len(E),h=E.length,N=sub(mul(Q(7-m),w),mul(Q(7),delta)),ans=N[0]>0n?Number((6n*BigInt(m)*BigInt(h)*N[1])/(7n*N[0])):Infinity;
 let prefix=Q(0),low=null,bestZ=null;
 for(let [l,r] of E){let z=sub(mul(Q(7),prefix),mul(Q(m),l));if(!low||cmp(z,low)<0)low=z;
 prefix=add(prefix,sub(r,l));let t=sub(sub(mul(Q(7),prefix),mul(Q(m),r)),low);if(!bestZ||cmp(t,bestZ)>0)bestZ=t;}
 if(bestZ){let Z=sub(bestZ,mul(Q(7),delta));if(Z[0]>0n)ans=Math.min(ans,Number((6n*BigInt(m)*Z[1])/(7n*Z[0])));}
 if(m===1&&Number.isFinite(ans)&&7n*BigInt(ans)*delta[0]<6n*delta[1]){let M=E.reduce((a,[l,r])=>maxQ(a,sub(r,l)),Q(0)),U=sub(M,delta);if(U[0]>0n)ans=Math.min(ans,Number(U[1]/(7n*U[0])));}
 return ans;
}
function combinations(V,k){if(!k)return [[]];let out=[];for(let i=0;i<=V.length-k;i++)for(let C of combinations(V.slice(i+1),k-1))out.push([V[i],...C]);return out}
function search(V,k,delta=eps){
 let counts=Array(k+1).fill(0),max=Array(k+1).fill(0),tight=new Set(),best=null,witnesses=[],inf=0,below=0,empty=0;
 for(let removed of combinations(V,k)){let C=V.filter(x=>!removed.includes(x)),E=essential(C);counts[k]++;
 function dfs(E,m,l,A){
 if(!m){let q=len(E);if(cmp(q,delta)<=0){let W=[...C,...A].sort((a,b)=>a-b).join(',');if(!q[0])tight.add(W);else{below++;if(!best||cmp(q,best)<0){best=q;witnesses=[W]}else if(cmp(q,best)===0&&!witnesses.includes(W))witnesses.push(W)}}return;}
 if(!E.length){empty++;return}
 let R=cap(E,m,delta);if(!Number.isFinite(R)){inf++;return}max[m]=Math.max(max[m],R);
 for(let r=l;r<=R;r++)if(!C.includes(r)){counts[m-1]++;dfs(rem(E,r),m-1,r+1,[...A,r]);}
 }
 dfs(E,k,1,[]);
 }
 return {V,k,counts,max,tight:[...tight],best:best?str(best):null,witnesses,inf,below,empty}
}

for(let V of [Array.from({length:13},(_,i)=>i+1),[1,2,3,4,5,6,7,8,9,10,11,13,24]])console.log(search(V,4));

```

Archive lenses: [terminal-only Gilbreath fragmentation](https://github.com/eliottcassidy2000/math/commit/ac8213350f5fab9e4670bd0eb7d14630a506caaf), [prefix rectangle minima](https://github.com/eliottcassidy2000/math/commit/47084430609d6566a517f34d220dca5a5020391d), [weighted interval gluing](https://github.com/eliottcassidy2000/math/commit/e3fd78a3acfd4429ca74063e3b59eb87911c3b5a). The next all-height census is five replacements; the exact named mass and joint speed cutoffs can reduce that search. Neither arbitrary thirteen-runner sets nor all possible zero founders are classified.
