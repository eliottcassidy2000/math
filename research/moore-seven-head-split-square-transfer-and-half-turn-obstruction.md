# Seven-head (4,1,1) chart: complete alternating-square split bank, valid ladder and no self-paired half-turn

2026-12-26. Conditional on the seven-head size-14 equitable chart of a hypothetical degree-57 Moore graph. Uses the [named Fano double-cover seam](https://github.com/eliottcassidy2000/each-problem/commit/14c5a487a38110486037eba47f0f7e51b55dc6c9) and [global branch clock](https://github.com/eliottcassidy2000/each-problem/commit/1fe31017cf23771215ab089ce2652cda7d650967). This is only an internal leaf-cover theorem. It does not prove existence or nonexistence of the external 50-branch completion.

## 1. Exact four-cell bank, including split and mixed cases

Label quadruple rungs X--Y and Z--W; unit seams X--W and Y--Z. Fix generator exponents e_X=1,e_Y=−1,e_Z=f,e_W=−f. Canonical quadruple support Q={2,4,5,6} with sign mask 4285493 in lexicographic complement-of-Fano entries gives the entire quad by earlier theorem, up to independent physical sheet swaps in its two cells.

Let a,b be the choices of outgoing unit seams X→W and Y→Z; a,b∈{1,3} for coherent, 0 for split. Coherent admissibility requires a∈{f,3f} (when a nonzero), b∈{f,3f}; any split forces f=1 by the inverse clock. Thus eleven branch-compatible cases. For a coherent unit seam along exponent e, matched bit mask m records source sheet t maps to row i+e·a, sheet t XOR m_i. For split it takes 14 mask bits m=(p,q): source sheet u at i uses t=u XOR p_i, lands in branch j=i+e(1+2t) and sheet t XOR q_j. Both are exact physical perfect matchings; a split branch contact carries one edge, not two.

Fix quad matrices N:X→Y and M:Z→W. Given X→W matching U and Y→Z matching V, the unique possible additional physical four-cycles are alternating squares, equivalent to a nonempty intersection between the actual two-step images through Y and W. For candidate y→z, valid iff {U(x): x adjacent to y via N} is disjoint from the row M(z). This gives all allowed transitions for each y. For coherent bottom pick each bit independently subject to both sheet tests. For split bottom enumerate its seven source bits, intersect the two possible target-bit masks at each target branch; the product of remaining target choices counts every physical V exactly once. Enumerate all top unit masks in the same way. Exact table (a,b,f; number of top/bottom matching pairs):

    0,0,1 : 168 (168 distinct top masks, each unique bottom)
    0,1,1 : 0
    0,3,1 : 0
    1,0,1 : 0
    1,1,1 : 2
    1,1,5 : 0
    1,3,1 : 0
    3,0,1 : 0
    3,1,1 : 0
    3,3,1 : 2
    3,3,3 : 0.

Thus mixed modes impossible; coherent case agrees with the all-1/all-3 independent signed equations. Both split survives, as also independently recovered in the [split-count erratum](https://github.com/eliottcassidy2000/each-problem/commit/ba35ac61545f6960feb51c6b7d733b1c89c45921). The mistaken six-path argument counts a split block twice; both-split row-branch aggregate demand is 2 or3, not6. These are degree-five partial cover windows on 56 sites, not completed seven-head charts.

## 2. Correct shared-rung gauge and exact ladder transition

For a ladder of paired unit cycles, name rung i as top X_i to bottom Y_i, quadruple partner. Fix the quadruple sign in its own generator coordinates, top→bottom in every rung. Since split unit steps invert e, take e_i=(−1)^i e_0 on top; bottom has opposite. In coordinates normalized by e_i, each quad X_i→Y_i has the SAME canonical sign mask. At the edge i→i+1, the two unit seams have signs + and − and the second quad is viewed as bottom→top. Consequently use M=qmat(−1)^T rather than qmat(+1) in the preceding enumeration when both signs are fixed top→bottom. This is the indispensable shared-rung gauge.

For each split square in this convention, let U=(p,q), V=(p',q'). The state at rung i is the pair of outgoing source masks (p,p'), encoded p+128p'. The next outgoing state is (complement(reflect(q)),complement(reflect(q'))), where reflect reverses branch index i→−i, because its local generator is inverted and each sheet must use the other residual choice. This is an exact physical condition: the incoming edge at a target uses shift type t on sheet q_j XOR t, and outgoing type0 must use its other sheet. No new choice of gauge between consecutive squares is made.

Enumeration gives 84 states and 168 edges. Every state has in-degree/out-degree2, and the graph is exactly 21 disjoint bidirected K_2,2 components. For example state 8203→4207 uses (U,V)=(1035,15808), and 4207→8203 uses (5999,16032). These two edges build a literal three-rung ladder, with intermediate rung degree6 and outer degree5, zero triangles/C4, and no repeated branch neighbor at any vertex (84-site direct check). Hence consecutive split squares DO glue. A corresponding [independent full paired-cycle constructor](https://github.com/eliottcassidy2000/each-problem/commit/cc547441a17600db0d717350198380db3eb579f2) confirms even lengths4,6,8,10,12,14. With the above repeated two-transition loop the same pair of split cycles is possible; only the two unit-only four-cycles need an extra check when l=4. In all 672 length-four transfer walks neither unit cycle returns a physical vertex, so no additional C4.

## 3. Why a fully square-covered unit cycle cannot pair with itself, even split

Suppose the quadruple involution maps a whole unit cycle onto itself and every unit edge maps to a unit edge (every edge is in an alternating square). As a fixed-point-free cycle automorphism without mapping a vertex to a unit neighbor, it must be the half-turn. A reflection either fixes a vertex or exchanges adjacent sites, impossible. Its length l is even; inversion of the seven-clock on each split unit, together with inversion at the quad partner, implies l/2 odd.

Under the half-turn, the rung is now read with top/bottom interchanged and with branch coordinates reflected. In the earlier canonical quad sign convention, the reversed/reflected actual sign is Q(−j,−i) on branch entry (i,j); to restore Q(i,j) one must perform row/column sheet gauges R,C satisfying

    R_i XOR C_j = Q(i,j) XOR Q(−j,−i).

Exact check gives the only possibilities (R,C)=(25,25) or (102,102), decimal masks LSB branch0 (global simultaneous flip accounts for the second). Thus the half-turn role swap on state (p,p') is

    ( reflect(p') XOR R, reflect(p) XOR C ).

For each gauge possibility the finite check of all 84 transfer states gives: 72 states go to DIFFERENT components, and 12 to the SAME bipartition side of their own K_2,2 component. None goes to the opposite side of the same component. But l/2 transitions is an odd walk in one bipartite component and would have to reach precisely the opposite side of that component. Contradiction. This excludes a fully square-covered self-paired split cycle, while split cycles on distinct paired components remain locally viable. The all-coherent no-half-turn has the simpler alternating exponent argument; no mixed ladder survives the square bank.

## 4. Reproduction code

All 11 local cases and the shared-rung bank can be replayed without a SAT package. Row bitsets contain physical sites, with branch bits 2i and2i+1. The code constructs every top split/coherent matching, then enumerates all possible bottom source masks and intersects target choices. The reflection and role-swap checks use the very same canonical Fano gauge.

```js
const mod=x=>(x%7+7)%7,Q=[2,4,5,6],id=Array.from({length:7},()=>Array(7).fill(-1));
let ix=0;for(let i=0;i<7;i++)for(let j=0;j<7;j++)if(Q.includes(mod(j-i)))id[i][j]=ix++;
const sig=(i,j)=>4285493>>id[i][j]&1;
function qmat(e){
 let rows=new Uint16Array(14),cols=new Uint16Array(14),d=Array.from({length:6},(_,i)=>i+1).find(i=>mod(i*e)===1);
 for(let a=0;a<7;a++)for(let z of Q){let j=mod(a+e*z),s=sig(mod(a*d),mod(j*d));
  for(let u=0;u<2;u++){let x=2*a+u,y=2*j+(u^s);rows[x]|=1<<y;cols[y]|=1<<x}
 }return {rows,cols}
}
function map(e,mode,mask){
 let X=new Uint8Array(14);
 for(let i=0;i<7;i++)for(let u=0;u<2;u++){
  let c=mask>>i&1,t=u^c,j=mod(i+e*(mode||(t?3:1))),v=mode?t:t^(mask>>(7+j)&1);
  X[2*i+u]=2*j+v
 }return X
}
function enumerate(a,b,f,shared=false){
 let N=qmat(1),Q2=qmat(shared?-1:f),M=shared?Q2.cols:Q2.rows,sol=[];
 for(let U=0;U<(a?128:16384);U++){
  let u=map(1,a,U),allowed=new Uint16Array(14);
  for(let y=0;y<14;y++){let W=0;for(let x=0;x<14;x++)if(N.cols[y]>>x&1)W|=1<<u[x];
   for(let z=0;z<14;z++)if(!(M[z]&W))allowed[y]|=1<<z
  }
  if(b){
   let opts=[];
   for(let i=0;i<7;i++){let j=mod(i-b),v=[];for(let k=0;k<2;k++)
    if((allowed[2*i]>>(2*j+k)&1)&&(allowed[2*i+1]>>(2*j+(1^k))&1))v.push(k);
    opts.push(v)
   }
   function choose(i,V){if(i===7){sol.push([U,V]);return}for(let k of opts[i])choose(i+1,V|k<<i)}
   choose(0,0);
  }else{
   for(let p=0;p<128;p++){
    let opts=new Uint8Array(7).fill(3),ok=true;
    for(let i=0;i<7&&ok;i++)for(let u=0;u<2;u++){
     let t=u^(p>>i&1),j=mod(i-(t?3:1)),A=0;
     for(let q=0;q<2;q++)if(allowed[2*i+u]>>(2*j+(t^q))&1)A|=1<<q;
     opts[j]&=A;if(!opts[j]){ok=false;break}
    }
    if(ok){function choose(j,V){if(j===7){sol.push([U,V]);return}for(let q=0;q<2;q++)if(opts[j]>>q&1)choose(j+1,V|q<<(7+j))}choose(0,p)}
   }
  }
 }return sol
}
for(let a of [0,1,3])for(let b of [0,1,3])for(let f=1;f<=6;f++){
 if((a===0?f!==1:![f,mod(3*f)].includes(a))||
    (b===0?f!==1:![f,mod(3*f)].includes(b)))continue;
 let S=enumerate(a,b,f),tops=new Set(S.map(x=>x[0]));
 console.log(a,b,f,S.length,tops.size)
}
function rev(x){let y=0;for(let i=0;i<7;i++)y|=(x>>mod(-i)&1)<<i;return y}
let ed=enumerate(0,0,1,true).map(([u,v])=>[
 (u&127)|((v&127)<<7),(127^rev(u>>7))|((127^rev(v>>7))<<7),u,v]);
let vs=[...new Set(ed.flatMap(x=>x.slice(0,2)))],A=new Map(vs.map(v=>[v,ed.filter(e=>e[0]===v).map(e=>e[1])])),comp=new Map,side=new Map,count=0;
for(let v of vs)if(!comp.has(v)){
 let C=[v];comp.set(v,count);side.set(v,0);
 for(let x of C)for(let y of A.get(x))if(!comp.has(y)){comp.set(y,count);side.set(y,1-side.get(x));C.push(y)}
 if(C.length!==4||C.some(x=>A.get(x).length!==2||A.get(x).some(y=>side.get(x)===side.get(y)||!A.get(y).includes(x))))throw Error("not bidirected K22");
 count++
}
if(vs.length!==84||ed.length!==168||count!==21)throw Error("bank");
let gauges=[];
for(let r=0;r<128;r++)for(let c=0;c<128;c++){
 let ok=true;for(let i=0;i<7;i++)for(let d of Q){let j=mod(i+d);
 if(((r>>i&1)^(c>>j&1))!==(sig(i,j)^sig(mod(-j),mod(-i))))ok=false}
 if(ok)gauges.push([r,c])
}
for(let [r,c] of gauges){
 let diff=0,same=0;for(let v of vs){
  let w=(rev(v>>7)^r)|((rev(v&127)^c)<<7);
  if(!comp.has(w))throw Error("missing swap");
  if(comp.get(w)!==comp.get(v))diff++;
  else if(side.get(w)===side.get(v))same++;
  else throw Error("halfturn")
 }if(diff!==72||same!==12)throw Error("swap histogram");
 console.log(r,c,diff,same)
}
```

Archive lenses: [two-sheet cover](https://github.com/eliottcassidy2000/math/commit/4771aa3b3e226bd1428ed129e8570d6c44db4bc2), [named unit-distance contacts](https://github.com/eliottcassidy2000/math/commit/8c511fdf69bfad3c2d222582dfd209d78ef18687), [paired monodromy packing](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-order-p-integral-paired-monodromy-packing.md). The degree-five square window is a local gluing result; fully paired distinct cycles can extend internally, so future contradiction must involve external contacts or quotient patterns beyond the paired ladder. No unrestricted Moore-57 nonexistence claim.