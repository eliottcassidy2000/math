# Decimal repunit squares: intermittent rigidity, exact eight/ten threshold, and all-rung renewal family

2026-12-22. Continued from the signed three-mark square integer-energy theorem ([Kaczynski](https://github.com/eliottcassidy2000/math/commit/44bc59aad31deac0f18197aeb0225a148aec1275)) and the four-mark carry theorem ([Euclid](https://github.com/eliottcassidy2000/math/commit/9b01bc928bb951c860c36c16c551c8af6104422a), archival carry-machine route). For this note the decimal multiplier is R_m=1+10+...+10^(m-1), with no spacing between marks. We ask when x and R_m²x can both eventually have digits 6 and 7. All results concern this simultaneous restriction, not pi's individual digit occurrence.

## Exact new conclusions

- m=8: every surviving tail is eventually periodic with period dividing 7. All 128 pure 7-position binary words (including the constants) work. No irrational pair is possible.
- m=10: every surviving tail is eventually period dividing 11, **or** it is an arbitrary renewal tape of isolated ones with successive gaps 10 or 11, or the complement of such a tape. Both renewal types admit irrational examples. The nonperiodic part has entropy log lambda, where lambda>1 satisfies lambda^(-10)+lambda^(-11)=1.
- More generally every m>=10 with m=1 mod9 has an arbitrary renewal family with gaps m,m+1, and its complement. Hence one cannot extend the m=4 or m=8 rationality result to every positive repunit square.

## Infinite construction, and why the two periodic families are real

Write x=2/3+B where B has binary digits u_i. This notation can be applied at any late cutoff; multiplying by a fixed integer commutes with shifting the decimal tail modulo 1. If 3 does not divide m, then R_m²=1 mod3 so the constant 2/3 is preserved modulo 1. The coefficient stencil of R_m² is the width 2m-1 symmetric integer tent (1,2,...,m,...,2,1). Center it at each digit. Choose a one tape whose consecutive pulse positions differ by m or m+1. At every sufficiently late site only its two closest bounding pulses can contribute to the tent sum. If their distance is d, the sum in the interior where both contribute is 2m-d, and at the integer endpoints and the short edge intervals the sum is either m or m-1. Thus the whole tent sum is m or m-1.

For m=9k+1 these are 9k+1 and 9k. The constant genuine carry c=k gives the exact output bit w_i+c-10c=w_i-9k. This proves the renewal construction with no truncated-tail approximation; non-eventually-periodic gap choices give irrational inputs. Also R_m²=1 mod9 in this family, so replacing u by its complement preserves the restriction by reflection about the sum of the two endpoints 13/9. The topological entropy of the pulse family is log(lambda_m) for lambda_m^(-m)+lambda_m^(-m-1)=1, from the two independent return words (finite prefixes multiply only by bounded factors).

For any n, write R_n=(10^n-1)/9. Modulo N=10^n-1, we have R_n²=n R_n (since R_n=n mod9). For m=n+1, R_m=1+R_n mod N, hence R_m²=1+(n+2)R_n. If n=7 mod9, this is 1 mod N: every purely n-periodic input is fixed. For m=n-1, R_m=R_n-10^(n-1) mod N, hence R_m²=10^(2n-2)+(n-2)R_n modulo N. If n=2 mod9, the latter term vanishes, leaving a pure rotation by two places backwards. In particular the 7-period and 11-period families at m=8,10 are explicit, not extrapolated from a finite decimal prefix.

## Exact carry graph

Let W_i=sum_(j=0)^(2m-2) min(j+1,2m-1-j) u_(i+j). The integer carry c_i satisfies
```
W_i+c_(i+1)=10c_i+q+v_i,   v_i in {0,1},
q=6 if 3|m, else 0,
0<=c_i<=floor(m²/9).
```
If 3|m, the original 2/3 baseline disappears and the output digit must be 6+v_i; otherwise q=0. Bounds on c follow by interpreting the remaining normalized product tail before the current digit as a real sum of weights times binary decimal tails. Conversely any infinite path solving these equations with bounded carries determines the correct product: multiply equations by 10^-i, sum, and the carry terms telescope, leaving an integer. The result has prescribed digits with no endpoint ambiguity.

A state is (the next 2m-2 binary digits,carry). An arc appends bit 0 or 1 and chooses output bit 0 or 1; next carry is determined. Repeatedly peel vertices of zero indegree or zero outdegree. Every eventual infinite digit path eventually lives in a cyclic SCC of the remaining core. In the following table N is full state count, V,E are after both peels. A pair (n,e) names the vertex/edge counts of a genuine SCC with branching.
```
m   N          V    E       branching components (n,e)
2   4          1    1       none
3   32         5    6       (5,6)
4   128        11   11      none
5   768        27   30      (22,25)
6   5120       81   86      (35,39),(11,12)
7   24576      230  249     (145,164)
8   131072     128  128     none
9   655360     654  686     (221,237),(175,185),(110,116)
10  3145728    2064 2066    (19,20) twice
```
For m=8, all 128 surviving states are covered by the period-7 witnesses above (each 7-word gives a distinct 14-bit state prefix, unique carry); this and the total edge count 128 prove exact classification. For m=10, all 2048 period-11 words are likewise distinct states. The remaining graph consists of exactly 184 plain 11-cycles, two fixed points and two 19-state strongly connected graphs, each with two return loops of lengths 10,11. In one branch component their labels, read from oldest input digit, are 0000000010 and 00000000100; in the other they are their complements. Hence arbitrary traversal of one is exactly the claimed renewal family, up to finite head and rotation. The period-11 singleton pulses occur inside the renewal graphs, not as extra SCCs. The branching results at m=3,5,6,7,9 show positive topological entropy but we do not assert a closed formula for them here.

## Reproducible exact finite certificate, m<=10

```js
function census(m){
 let L=2*m-2,B=2**L,C=Math.floor(m*m/9)+1,N=B*C,q=m%3===0?6:0;
 let w=Array.from({length:L+1},(_,j)=>Math.min(j+1,L+1-j));
 let out=new Int32Array(4*N).fill(-1),rev=new Int32Array(4*N).fill(-1);
 let I=new Uint8Array(N),O=new Uint8Array(N);
 for(let x=0;x<B;x++){
  let s=0;for(let j=0;j<L;j++)s+=w[j]*((x>>(L-1-j))&1);
  for(let c=0;c<C;c++)for(let bit=0;bit<2;bit++)for(let v=0;v<2;v++){
   let d=10*c+q+v-s-bit;if(d<0||d>=C)continue;
   let f=x*C+c,t=((2*x+bit)%B)*C+d;
   if(I[t]>=4||O[f]>=4)throw Error("degree");
   out[4*f+O[f]++]=t;rev[4*t+I[t]++]=f;
  }
 }
 let queue=new Int32Array(N),gone=new Uint8Array(N),end=0;
 function remove(i){if(!gone[i]){gone[i]=1;queue[end++]=i}}
 for(let i=0;i<N;i++)if(!I[i]||!O[i])remove(i);
 for(let j=0;j<end;j++){
  let i=queue[j];for(let k=0;k<4;k++){
   let t=out[4*i+k];if(t>=0&&!gone[t]&&--I[t]===0)remove(t);
   let f=rev[4*i+k];if(f>=0&&!gone[f]&&--O[f]===0)remove(f);
  }
 }
 let alive=[];for(let i=0;i<N;i++)if(!gone[i])alive.push(i);
 let adj=new Map(alive.map(i=>[i,Array.from(out.subarray(4*i,4*i+4)).filter(t=>t>=0&&!gone[t])]));
 let V=alive.length,E=alive.reduce((s,i)=>s+adj.get(i).length,0);
 let ids=new Map(),low=new Map(),stack=[],on=new Set(),scc=[],time=0;
 function dfs(i){
  ids.set(i,time);low.set(i,time++);stack.push(i);on.add(i);
  for(let j of adj.get(i)){
   if(!ids.has(j)){dfs(j);low.set(i,Math.min(low.get(i),low.get(j)))}
   else if(on.has(j))low.set(i,Math.min(low.get(i),ids.get(j)));
  }
  if(ids.get(i)===low.get(i)){
   let a=[],j;do{j=stack.pop();on.delete(j);a.push(j)}while(i!==j);scc.push(a)
  }
 }
 for(let i of alive)if(!ids.has(i))dfs(i);
 let shapes={};for(let a of scc){
  let n=a.length,e=a.reduce((s,i)=>s+adj.get(i).filter(j=>a.includes(j)).length,0);
  shapes[n+","+e]=(shapes[n+","+e]||0)+1;
 }
 if(m===10){
  let branches=alive.filter(i=>adj.get(i).length===2);
  let words=branches.map(i=>adj.get(i).map(j=>{
   let a=[i];while(j!==i){a.push(j);if(adj.get(j).length!==1)throw Error("nested branch");j=adj.get(j)[0]}
   return a.map(z=>Math.floor(z/C)>>(L-1)).join("");
  }));
  if(JSON.stringify(words)!=='[["00000000100","0000000010"],["1111111101","11111111011"]]')throw Error("branch labels");
 }
 return {m,N,V,E,shapes};
}
for(let m=2;m<=10;m++)console.log(census(m));
```
The graph generation uses only small integers. For m=10 up to 4 arcs per state are guaranteed by the two next bits, and the analogous predecessor choices. Source and sink trimming removes a state only if it cannot lie on a bi-infinite physical path; for eventual tails discarding a finite transient prefix is valid.

## Three independent archive bridges

- [Repunit carry variance and disagreement spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md): preserve cyclic carry histories before taking scalar statistics. Here the two 19-state graphs are lost if only total population is retained.
- [Dyadic Gilbreath exact renewal lane budget](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-dyadic-binary-guard-renewal-exact-lane-budget.md): ordered pulse locations matter, not only counts. The exact tent sum here is controlled by pulse spacings m,m+1 and creates arbitrary nonperiodic tapes.
- [Rule 30 all-loss gap-share deadline](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-rule30-gap-share-all-loss-quasipolynomial-deadline.md): distinguish zero-loss cyclic components from genuine return branching. Here a (19,20) SCC yields renewal entropy whereas a 128-state union of cycles remains rational.

The goal concerning pi is not settled. These controls show how a single multiplier's square can either force rationality or leave a nonperiodic family, depending on genuine carry topology.
