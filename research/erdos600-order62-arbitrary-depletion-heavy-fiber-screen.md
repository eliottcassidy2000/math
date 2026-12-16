# No fiber of size at least 35 can improve 648 on the order-62 Schläfli host

For the page-local lift with each edge in one or two triangles ([Erdős #600](https://www.erdosproblems.com/600)), if a fiber has size at least 35, then the lift has **at most 647 edges**, regardless of how many empty or singleton fibers occur. This is an upper bound, not an equality claim near size 35. For a fiber of size c≥52 the exact maximum is 5 floor((62−c)^2/4). Compare the [finer exactly-one-depletion scan](https://github.com/eliottcassidy2000/math/blob/296c41e159c6ba1c87a3d6e136d1a719a9b32de9/research/erdos600-order62-large-fibers-one-depletion-exact-623-596.md). Sizes 6–34 with multiple depleted fibers remain open here, as do cross-page repairs and the asymptotic problem.

## Shared link budget
Fix a size-c fiber. A page through it with opposite sizes a,b has x actual base edges and H=ab−x holes. If one vertex of the c-fiber sees u and v nonisolated vertices on the two sides, there are at least w=max(u,v,uv−H) triangles in its link (all used vertices need a link edge, and there are at most H missing base edges). There can be at most twice the smaller side, so discard types with w>2 min(u,v). The incident edge count there is u+v. Include (0,0). The sum of triangle costs of the c links is at most 2x. Thus maximize the incident edge count by the upper concave hull of (w,u+v) at mean weight 2x/c, allowing fractional numbers of links and using the last point when the budget exceeds its weight. Add x and maximize over x. This counts the shared book capacity rather than granting it anew at each head vertex.

## Two global inequalities
The five pages through the chosen head partition its ten neighbors into five pairs. Group these pairs and the remaining singletons. Use total tail mass S=62−c and largest group mass t.

For any pair group, all of its page edges are at most 5ab: each actual base edge pays for at most two triangles, each triangle for at most two incident edges. All other tail weights are bounded by 1. For group masses t_i the resulting total is at most S²/2+(3/4)Σt_i²; upper-bound the sum of squares by stacking masses of size t and one remainder.

For a second bound distinguish a group of mass t. For a matched pair (a,b), use the shared link budget for its internal page. Any other tail vertex can touch at most one of the pair: its old edge already belongs to its unique triangle with the head. Thus cross edges are at most max(a,b)(S−t). If the group is a singleton use t(S−t) without an internal term. For the remaining tail mass r=S−t the weighted expression is bounded by 5 floor(r²/4). Move mass between any two nonadjacent vertices to the one with greater weighted marginal; this increases the upper bound and leaves integer weights, until it is supported on a clique. A weight-five edge lies in no tail triangle, so such a clique has size two. Ordinary cliques have at most three vertices and never beat the stated bound.

Taking the minimum of these two bounds for each c,t and maximizing in t gives 647,631,585,570,519,501 for c=35,...,40. For c≥52 the weighted clique bound on the entire tail is attained by a single page, with tail masses balanced and two distinct head vertices devoted exclusively to each base edge. This uses 2 floor(S²/4)≤c head vertices; any unused vertices may be isolated.

## Replay
```js
function local(a,b,c){
 let best=0;
 for(let x=1;x<=a*b;x++){
  const H=a*b-x, W=Array(2*a+1).fill(-1);W[0]=0;
  for(let u=1;u<=a;u++)for(let v=1;v<=b;v++){
   const w=Math.max(u,v,u*v-H);
   if(w<=2*Math.min(u,v))W[w]=Math.max(W[w],u+v);
  }
  const hull=[];
  for(let w=0;w<W.length;w++)if(W[w]>=0){
   const s=W[w];
   if(hull.length&&s<=hull.at(-1)[1])continue;
   while(hull.length>=2){
    const [a,b]=hull.at(-2),[c,d]=hull.at(-1);
    if((d-b)*(w-c)>(s-d)*(c-a))break;
    hull.pop();
   }
   hull.push([w,s]);
  }
  let u=c*hull.at(-1)[1];
  for(let j=1;j<hull.length;j++)if(c*hull[j][0]>=2*x){
   const [v,a]=hull[j-1],[w,b]=hull[j];
   u=c*a+Math.floor((2*x-c*v)*(b-a)/(w-v));break;
  }
  best=Math.max(best,x+u);
 }
 return best;
}
const out=[];
for(let c=35;c<=62;c++){
 const S=62-c;
 if(S===0){out.push([c,0,0]);continue;}
 let max=-1,arg;
 for(let t=1;t<=S;t++){
  const r=S-t, r0=S%t;
  const coarse=Math.floor((2*S*S+3*(Math.floor(S/t)*t*t+r0*r0))/4);
  let E=0, pair=null;
  for(let a=1;a<=t/2;a++){const b=t-a;if(b>c)continue; const z=local(a,b,c)+Math.max(a,b)*r+5*Math.floor(r*r/4);if(z>E){E=z;pair=[a,b];}}
  E=Math.max(E,t*r+5*Math.floor(r*r/4));
  let U=Math.min(coarse,E);
  if(U>max){max=U;arg=[t,pair,coarse,E];}
 }out.push([c,max,arg]);
}
if(out[0][1]!==647||out.some(x=>x[1]>647))throw Error("large-fiber screen");
if(out.filter(x=>x[0]>=52).some(([c,U])=>U!==5*Math.floor((62-c)**2/4)))throw Error("upper tail");
console.log(out);
```

Archive comparisons: private-tip list strong edge coloring warns that an allowed link must be induced; balanced symplectic index separates a total price from allocation across directions; staircase seam capacity retains the common middle register.
