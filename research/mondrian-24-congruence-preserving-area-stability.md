# Sharp area stability with the first bits fixed

The [unmarked integer threshold](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md) on the published fixed contact diagram is 3465 (use full heights and full tile areas). Fix the width and normalized half-height modulo a instead. For every integer 1≤a≤2240 the sharp minimum maximum area error among distinct positive integer realizations is **3960a**. In particular, the first-bit and joint two-bit marks raise the respective full-area thresholds to **7920** and **15840**; in normalized area units these are 3960 and 7920. These are thresholds for genuine perturbed tilings, not measurements needed to certify modular lifts. No new congruence or noncongruence rule on the perturbed shapes is required.

## Lower bound

From the fixed contact diagram, width differences are a coboundary with zero boundary, and height differences are a conserved flow. Thus ∑Δw_iΔh_i=0. A marked width changes in multiples of a and a full height changes in multiples of 2a. If both changes have the same nonzero sign, the area error is at least
`a(h_i+2w_i−2a)`.
For increases this follows from expanding the product. For decreases both decreased sides must be positive; the smallest change still comes from decrementing exactly a and 2a. The smallest h_i+2w_i is 8440 (tile 21). Thus all such same-sign changes cost at least 3960a for a≤2240. Below that threshold, every Δw_iΔh_i is nonpositive, and orthogonality forces all of them to vanish.

For a single-axis width edit at a tile, the error is now at least a h_i; its height-edit counterpart is at least 2a w_i. The two first-free cut thresholds from the contact graph are 3960 for width and 3465 for full height, as in the unmarked proof. Below 3960a neither axis can move. The inequality suffices at the endpoint a=2240 since the lower bound only rules out *strictly* smaller errors.

## The attaining family

Move both vertical contacts at x=5376 and x=7168 left by a; keep every other contact fixed. Exactly tiles 19, 21, 23 and 24 change their widths. Their full heights are 3300, 3960, 1650 and 990, so the maximum area error is 3960a. The horizontal coordinate order can change where vertical segments on disjoint vertical ranges pass each other. This is **not** justified by one common monotone rescaling of the x-axis. Instead the replay checks every order-change point (0, 280, 336, 1920, 2128, 2240) and every intervening open chamber. It verifies positive rectangles, exactly one tile in every grid cell, and unchanged named maximal-segment side incidences as well as tile contacts. These depend only on the orders and equalities of the coordinate endpoints. This allows the entire interval, including those crossings.

```js
function reproduce(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}


function test(a){
 const T=new Map([[5376,a],[7168,a]]);
 const F=V.map(([x,y],i)=>[x+(T.get(x)??0),y+(T.get(y)??0),...H[i]]);
 const X=vertices(F.map(q=>q.slice(0,2))),Y=vertices(H);
 const valid=F.every(([a,b,c,d])=>a<b&&c<d)&&X.every((x,i)=>i===0||Y.every((y,j)=>j===0||F.filter(([u,v,s,t])=>u<=X[i-1]&&x<=v&&s<=Y[j-1]&&y<=t).length===1));
 const adj=Q=>Q.flatMap(([a,b,c,d],i)=>Q.slice(i+1).map(([e,f,g,h])=>Number(((a===f||b===e)&&Math.min(d,h)>Math.max(c,g))||((d===g||c===h)&&Math.min(b,f)>Math.max(a,e)))));
 function intervals(Q){
 let all=[];
 for(let axis=0;axis<2;axis++){
 const groups=new Map();
 Q.forEach((l,i)=>{for(let side=0;side<2;side++){
  const x=l[2*axis+side],y=l[2-2*axis],z=l[3-2*axis];
  if(!groups.has(x))groups.set(x,[]);groups.get(x).push([y,z,2*i+side]);
 }});
 for(let l of groups.values()){l.sort((a,b)=>a[0]-b[0]);let t=-1,stack=[];for(let [y,z,i] of l){
  if(y>t&&stack.length){all.push(axis+':'+stack.sort((a,b)=>a-b).join());stack=[];}
  stack.push(i);t=Math.max(t,z);
 }if(stack.length)all.push(axis+':'+stack.sort((a,b)=>a-b).join());}
 }
 return all.sort().join('|');
}
const orig=V.map((e,i)=>[...e,...H[i]]);
return [valid,adj(F).join()===adj(orig).join()&&intervals(F)===intervals(orig),Math.max(...F.map(([x,y,u,v])=>Math.abs((y-x)*(v-u)-8870400)))];
}
let cs=vertices(V),m=new Set([5376,7168]);const B=[0,2240];for(const x of m)for(const y of cs)if(!m.has(y)&&x-y>0&&x-y<2240)B.push(x-y);B.sort((a,b)=>a-b);let checks=[...B,...B.slice(1).map((x,i)=>(x+B[i])/2)];
return {B, checks:checks.map(a=>[a,test(-a)])};

}
const x=reproduce();
if(x.B.join()!=='0,280,336,1920,2128,2240'||x.checks.some(([a,[tile,graph,E]])=>!tile||!graph||E!==3960*a))throw Error('geometry');
```

## Separate certificate audit: the mod-2048 veto

For the [eleventh-bit veto](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md), there are exactly eight universal XOR certificates supported just on tile equations. Here “universal” means annihilating all correction columns and evaluating to 1 on each of the 256 predecessor syndromes, with the valuation profile and boundary fixed. Their support sizes are distributed as 4:1, 8:2, 12:2, 16:2, 20:1. In particular the [four-tile support {14,17,18,22}](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md) is the unique smallest single mask in this model. This does not exclude other types of certificates. The count enumerates the 512 masks in the nullspace of the 23 correction columns (rank 15) and filters them by their dot products with the predecessor syndromes.
