# Four simultaneous 2-factors in the Sylow–line Levi graph

Take the [literal 1750-by-1750 incidence graph and enumeration order](https://github.com/eliottcassidy2000/math/blob/1451ef68eac0d24b1a45453fee7f6a34f9949525/05-knowledge/results/shannon_sylow_line_uniform_positive_double_cover_20261212.md). A binary two-cover on each side labels its vertices 0/1 so each vertex has two neighbors of each label. Thus the *pair* of covers divides all 7,000 edges into four disjoint 2-regular bipartite graphs, one for each ordered label pair. Each graph has 875 points and 875 lines. This turns a uniform integer filling into a simultaneous cycle-packing problem without changing any incidence.

## Keeping both translation symmetries: exact minimum 40

Use the free action of the two commuting affine translations from the cited replay. The 70+70 quotient has no parallel edges (checked exactly on the four neighbors of all 70 point representatives). Every edge carries a voltage in F_5^2, obtained by comparing its line endpoint to its line-orbit representative. Each quotient color-pair cycle of length d lifts to 25 cycles of length d if its summed voltage is zero, and five cycles of length 5d otherwise. This follows by taking one circuit and observing that it translates the 25 sheets by the summed voltage. In particular, counts on this symmetric chart are multiples of five.

Evaluate the 160 line covers and 1152 point covers enumerated by the cited replay, retaining the representatives whose first bit is zero (complement on either side permutes the four factors). The 46,080 pairings have minimum total **40** cycles; no individual factor ever has fewer than ten. There are 960 complementary-orbit representatives at the minimum. Histogram (total cycles : pairings):

`{"40":960,"45":2160,"50":6480,"55":8280,"60":7480,"65":5880,"70":4920,"75":2520,"80":2920,"85":1920,"90":1240,"95":400,"100":680,"105":120,"115":40,"120":80}`

One minimum has point mask `0111001100101011010000010111100100110011000101011111000010111101011000` and line mask `0110010110011001010101000101011101101101001011111111110001100000000100`. Quotient factor length pairs are (6,64), (8,62), (6,64), (8,62) with all eight voltages nonzero.

## Preserve the local demand, not the whole translation action

For any two balanced binary covers on one side, take the sites where they differ. At each opposite-side vertex, pair sites changing 0→1 with sites changing 1→0. The union of those pairings is a graph. Switching any union of its connected components preserves every opposite-side sum exactly: at each vertex, matched changes are either made together or not made at all. This is an exact gluing rule and makes no symmetry assumptions. It also proves every pair of binary two-covers is connected by such balanced moves, without saying which moves lower a particular objective.

Applying this rule, a pair of fillings has **16** cycles, with factor lengths `[[1600,150],[1550,40,40,40,40,40],[1600,150],[1550,40,40,40,40,40]]`. The point cover retains the vertical order-five subgroup but not the full order-25 group; the line cover retains the full group. This is a witness, not an unrestricted minimum. The labels still make the original integer equations true at all 3,500 vertices. The lost symmetry is useful: five old lifts are no longer required to carry the same local move.

To replay the invariant minimum, retain all solutions inside the cited search (replacing its terminal case by a push), build the voltage table, and run this cycle reader on the two complementary half-banks. Here G[v] contains triples [neighbor, translation a, translation c], and the opposite direction negates both coordinates.

```js
function cycles(p,l,G){
const x=[...p,...l],seen=new Uint8Array(140),ans=[[],[],[],[]];
for(let i=0;i<70;i++)for(let c=0;c<2;c++)if(!(seen[i]>>c&1)){
 let v=i,prev=-1,a=0,b=0,t=0,l0=x[i],l1=c;
 do{seen[v]|=1<<(v<70?l1:l0);let e0=null;for(const e of G[v])if(x[e[0]]===(v<70?l1:l0)&&e[0]!==prev){e0=e;break;}if(!e0||t>=140)throw Error("bad cycle");a+=e0[1];b+=e0[2];t++;prev=v;v=e0[0];}while(v!==i);
 ans[2*l0+l1].push([t,a%5===0&&b%5===0?1:5]);
}
return ans;
}
```

For an independent check of the 16-cycle witness, append this snippet to the cited replay. Hex masks are in index order, high bit first within a nibble, padded with two zeros. No optimization or randomness is needed to check the certificate.

```js
const decode = s => [...s].flatMap(c => [...parseInt(c,16).toString(2).padStart(4,"0")].map(Number)).slice(0,1750);
const point = decode("d510ff431354eb4355354d6b456b52477c2c72d4354b54d754c7159d1517f21b45563575155f070755b49479746555595674477c2c6555d15b495555556b41786e2785e2b8ae178ae1785e2786e1785e1b8ae1786e2785e2786e2785e17933d2b4acab4ad2b4a4af32ccb32cc94bccb2a4af32d2b32d2b4ad292bd4b3215c679985b9585b9985b19e5619c5b968679585b16c6795a6616c679985b99b0bc3713c4f0bc370bc2f13c570bc3713c2f0dc2f0dc2f13c4f0dc2f0bc57135696ca705e6b25aa725c53a9c6b11e9b29c5695aa729c1b9ac6b05e6729aa70");
const line = decode("ca6c5c35a6ca6c5ac365ca6c5563caca6c56a3c5ca6c55a6c36593c55aa9639c555aa96953c55aa96953c55aa96395c55aa9d1667273459e519d1668e8f4599c9cd166b38553193b54cca4ed552e13b545d84ed51b193b5e13ca8e13196e13561e136c2e13946b1324ed5c4693b58d524ed5c4693b5b1164ed7091c2630c8c28b0c466c44ed698d13b566c44ed4d7113b535c44ed4504850484a98e5a4d725a59b25a69725a4b965a781f03d07c0f41e83e07a0f81f03c4784f11e23c27a0f81f03d07c0f41f03d07c0f81bbbbbbbbbbbbbbbbbbbbbbbbbffffffc");
if(inc.some(r=>r.reduce((n,v)=>n+line[v],0)!==2) ||
   lines.some(r=>r.reduce((n,v)=>n+point[v],0)!==2)) throw Error("not a filling");
const seen = new Uint8Array(1750), sizes=[[],[],[],[]];
for(let v=0;v<1750;v++)for(let c=0;c<2;c++)if(!(seen[v]>>c&1)){
 let a=v,b=-1,k=0,u=point[v];
 do{
  seen[a]|=1<<c;
  b=inc[a].find(j=>j!==b&&line[j]===c);
  a=lines[b].find(j=>j!==a&&point[j]===u);
  k+=2;
 }while(a!==v);
 sizes[2*u+c].push(k);
}
if(JSON.stringify(sizes)!=="[[1600,150],[1550,40,40,40,40,40],[1600,150],[1550,40,40,40,40,40]]")throw Error("cycle profile");
```
