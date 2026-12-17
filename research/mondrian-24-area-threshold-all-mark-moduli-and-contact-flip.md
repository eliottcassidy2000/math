# The complete mark-modulus ladder: area stability versus exact contacts

Fix the published 24-tile box and names. Preserve each width and each half-height modulo the same positive integer a. Distinguish two requirements:

1. **Segment equations:** both named contact-potential arrays still give positive tile widths and heights.
2. **Exact contacts:** the actual tiling retains the published tile adjacencies and named maximal segments.

The two agree on the sharp threshold through a=2687. Above it they separate.

| a | Segment equations | Exact contacts |
|---|---|---|
| 1–2239 | smallest maximum full-area error 3960a; two minimizers | same two |
| 2240–2687 | 3960a; one minimizer | same one |
| 2688–4199 | exactly four nontrivial layouts, cheapest error 4800a | no rival at any area error |
| ≥4200 | no rival | no rival |

This extends the [initial modulus range](https://github.com/eliottcassidy2000/math/blob/2acd120d0c73002d2fba7957fa9d3790ff82a29d/research/mondrian-24-congruence-preserving-area-stability.md) and reconciles the observed [four positive layouts at 4096 and freeze at 8192](https://github.com/eliottcassidy2000/math/blob/a51436fece2db010eafc3072b447c4389ba801a9/research/mondrian-24-authentic-coordinate-bits-sharp-area-stability.md): the four do tile, but they have a different tile adjacency. “Same diagram” can otherwise conflate these two models.

### Below the flip

A simultaneous positive width and height change costs at least a(h+2w+2a), where h is full height. A simultaneous negative change requires a≤min(w−1,floor((h−1)/2)); the maximum of this quantity over all tiles is 1979. When such a negative change is possible, it costs at least a(h+2w−2a)≥a(8440−3958)>3960a. Thus even at equality E=3960a, cut–flow orthogonality forces width and height edits onto disjoint tiles. This eliminates the earlier cutoff in the mixed-term estimate.

The heavy-edge reachability calculation forces every height unchanged (first free height cut would cost 6930a), and the only free width component is the two vertical contacts 5376 and 7168. Tile 21 limits their common shift to ±a. The positive sign is legal exactly until a reaches 2240, when tile 21 collapses. The negative sign is legal until a reaches 2688, when tile 19 collapses. The replay checks all affine endpoint-order chambers and the intervening equalities; both signs preserve the actual tiling and its named contacts throughout their stated legal ranges.

### Above the flip

Write every width contact coordinate as x_v+a t_v. For a directed edge u→v with original width w, positivity is exactly t_u−t_v≤floor((w−1)/a). Hence directed shortest path costs to the right boundary bound t_v above; those from the left boundary bound it below with a minus sign. The bounds decrease as the modulus increases; identical formulas apply to the height graph with step 2a.

At a=2688 all height contacts are frozen. The only possible width shifts are +a at contacts 2048, 3456, 5040, 6888. Since the edges linking them in this order have width <2688, a chosen shift forces all the later shifts: exactly the four nonempty suffixes are candidates. For a≤4199 they all satisfy the positive edge inequalities and give real, nonoverlapping box tilings; their exact maximum area errors, longest suffix first, are 6930a, 6300a, 5600a, 4800a. All four lose the adjacency of tiles 13 and 16: their original shared horizontal interval is [6888,9408], but the left endpoint of tile 13 becomes 6888+a>9408. Thus no choice preserves the original contacts. At a=4200 even the width paths pin every contact; monotonicity then gives the permanent freeze.

```js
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



function test(a,S){
 const T=new Map(S.map(u=>[u,a]));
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


const pairs=[[V,'W'],[H,'H']];
function bd(G,s){
 const vs=vertices(G), D=vs.length, cap=G.map(([u,v])=>Math.floor((v-u-1)/s));
 const L=new Map([[vs[0],0]]), R=new Map([[vs.at(-1),0]]);
 for(const v of vs.slice(1)) L.set(v,Math.min(...G.flatMap(([u,t],i)=>t===v?[L.get(u)+cap[i]]:[])));
 for(const u of vs.slice(0,-1).reverse()) R.set(u,Math.min(...G.flatMap(([t,v],i)=>t===u?[R.get(v)+cap[i]]:[])));
 return Object.fromEntries(vs.slice(1,-1).map(u=>[u,[-L.get(u),R.get(u)]]).filter(([u,[a,b]])=>a||b));
}


function samples(lo,hi,A,neg){
 const B=new Set([lo,hi]), C=vertices(V), s=new Set(A);
 for(const x of A)for(const y of C)if(!s.has(y)){
  const d=neg?x-y:y-x;if(lo<d&&d<hi)B.add(d);
 }
 const q=[...B].sort((a,b)=>a-b);return [...q,...q.slice(1).map((x,i)=>(x+q[i])/2)];
}
const ww=V.map(([a,b])=>b-a),hh=H.map(([a,b])=>b-a);
if(Math.max(...ww.map((w,i)=>Math.min(w-1,Math.floor((hh[i]-1)/2))))!==1979)throw Error('joint decrement');
if(Math.min(...ww.map((w,i)=>hh[i]+2*w))!==8440)throw Error('mixed cost');
for(const [sign,max] of [[-1,2687],[1,2239]])for(const a of samples(0,max,[5376,7168],sign<0)){
 const [v,g,e]=test(sign*a,[5376,7168]);if(!v||!g||e!==3960*a)throw Error('optimal signed cut');
}
const P=[2048,3456,5040,6888],D=bd(V,2688);
if(JSON.stringify(Object.keys(D).map(Number))!==JSON.stringify(P)||Object.values(D).some(x=>x.join()!=='0,1')||Object.keys(bd(H,5376)).length||Object.keys(bd(V,4200)).length)throw Error('directed freeze');
for(let j=0;j<4;j++)for(const a of samples(2688,4199,P.slice(j),false)){
 const [v,g,e]=test(a,P.slice(j));if(!v||g||e!==[6930,6300,5600,4800][j]*a)throw Error('high strip');
}

```
