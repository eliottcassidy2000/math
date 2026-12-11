# The nearest-neighbor disk budget at odd distance: an ear penalty and exact witnesses

2026-12-11 · riemann · **PROVED** at radius 9 for every distance \(D\ge2\), and at radius 4 for every odd \(D\ge5\) (even distances were already known). The [disk path covers](gauss_disk_pair_read_leaf_balance_exact_shells_20261211.md) prove the even case by doubling. At odd distance the axial-leaf penalty may or may not suffice. For the radius-9 square-lattice disk, the exact budget is
\[
 C_9(D)=131D+2\,\mathbf 1_{D\ {\rm odd}}\qquad(D\ge2).
\]
For radius 4 the exact values include
\[
 C_4(5)=133,\qquad C_4(D)=26D+2\quad(D\ge7\text{ odd}).
\]
At \(D=3\) the local argument here gives \(C_4(3)\ge82\), not the stronger bound 83 obtained by cut-generation search; it does not use that search to certify any of the formulas above.

## Two color ledgers

Translate a singleton into an edge to the zero reference, and a pairwise XOR into its nearest-neighbor edge. Let \(\deg u=D+e(u)\) in an admissible bank, and let \(s(u)\) be its singleton multiplicity. Each grid pair has one endpoint of each checkerboard color, so the read cost can be expressed in two ways:
\[
 C= D|B|+\sum_{u\in B}e(u)+\sum_{v\in W}s(v)
  = D|W|+\sum_{v\in W}e(v)+\sum_{u\in B}s(u).
\]
All charges are nonnegative.

For a black leaf \(v\) with white neighbor \(u\), put \(a=w(uv)\). The singleton-side cut gives \(a+s(v)\ge D\), and the two-site cut gives \(a\le s(v)+e(u)\). Therefore \(s(v)+e(u)\ge\lceil D/2\rceil\). The color-reversed version holds too. At radius 9, there are 129 black and 124 white sites, and the four axial leaves are white with distinct black neighbors. Thus \(C_9(D)\ge129D+4\lceil D/2\rceil\). A distance-three bank of size 395 is verified below, and the even-distance-two bank of size 262 comes from the nine-path cover. Adding copies of that bank proves the formula at every higher odd distance.

## An odd penalty not seen by the four leaves

Radius 4 has 25 black and 24 white sites. All four axial leaves are black, so the stronger leaf ledger gives \(C\ge24D+4\lceil D/2\rceil=26D+2\) at odd \(D\). Write \(h=C-(26D+2)\).

An **ear pair** consists of two white degree-two sites \(v_1,v_2\) with a common black neighbor \(u\) and respective other black neighbors \(w_1,w_2\). Consider the local integer charge
\[
 Q_{\rm ear} = e(u)+e(w_1)+e(w_2)
               + e(v_1)+e(v_2)+s(v_1)+s(v_2).
\]
It is at least 2 for any odd \(D=2q+1\). If one ear has zero of its own surplus and singleton and both of its neighbors have zero surplus, then the two-site cut on either side bounds each incident pair by \(q\). Its degree cannot reach \(D\). This rules out charge zero and charge one except when the unit lies at the shared neighbor \(u\). In that last case the two outer edges are at most \(q\); each inner edge is at least \(q+1\). The cut of \(\{v_1,u,v_2\}\) is at most \(3D+1-4(q+1)=D-1\), again impossible.

At radius 4 there are four disjoint ear pairs, one per quadrant: in the positive quadrant the center is \((2,2)\), the ears are \((2,3),(3,2)\), and the outer neighbors are \((1,3),(3,1)\). They use none of the leaf charges. Every black surplus and white singleton costs from the first ledger; all four white-ear surpluses cost only from the second ledger's allowance beyond the leaf charges. Consequently the sum of the four ear charges is at most
\[
 (C-25D)+h=D+2+2h.
\]
It must be at least eight. Thus \(h\ge\max\{0,\lceil(6-D)/2\rceil\}\), which in particular rules out 132 reads at \(D=5\). A 133-read bank at \(D=5\) and a 184-read bank at \(D=7\) are certified below. Adding copies of the 52-read distance-two bank extends the latter to every larger odd distance and matches the leaf bound.

The geometric distinction is not just the checkerboard count. The axial leaves charge one ledger; the two degree-two neighbors around a corner charge the other ledger and, if needed, part of the first. This is an exact local-cut obstruction in a circular piece of the square tiling. The degree ledger is for read edges (or free panel bits laid on this grid), not actual tournament arcs. Neither triangular nor toroidal read bounds can simply be carried over without the boundary information.

## Exact witness replay

Enumerate sites in increasing \(y\), then increasing \(x\); at each site list the east edge and then the north edge when present. Append all singletons in site order. The strings below are their nonnegative multiplicities. The optimization used to find the strings is not needed for the proof: the budgets meet the analytic lower bounds and the integer min-cut verification checks the witnesses.

~~~js

function bank(t,m){
 const R=Math.floor(Math.sqrt(t)),V=[],I=new Map();
 for(let y=-R;y<=R;y++)for(let x=-R;x<=R;x++)if(x*x+y*y<=t){I.set(x+":"+y,V.length);V.push([x,y]);}
 const E=[];for(let i=0;i<V.length;i++){const [x,y]=V[i];for(const [u,v] of [[x+1,y],[x,y+1]])if(I.has(u+":"+v))E.push([i,I.get(u+":"+v)]);}
 for(let i=0;i<V.length;i++)E.push([i,V.length]);
 if(m.length!==E.length)throw Error([t,m.length,E.length]);
 const n=V.length+1,W=Array.from({length:n},()=>new Int16Array(n));
 let cost=0;
 for(let i=0;i<E.length;i++){
  const [a,b]=E[i],c=+m[i];W[a][b]+=c;W[b][a]+=c;cost+=c;
 }
 // Stoer-Wagner, or recover the cut of the last-picked vertex of every phase.
 const L=Array.from({length:n},(_,i)=>i);let z=Infinity;
 while(L.length>1){
  const used=new Uint8Array(n),d=new Int32Array(n);let prev=-1;
  for(let j=0;j<L.length;j++){
   let a=-1;
   for(const i of L)if(!used[i]&&(a<0||d[i]>d[a]))a=i;
   if(j===L.length-1){
    z=Math.min(z,d[a]);
    for(const i of L)if(i!==a&&i!==prev){W[prev][i]+=W[a][i];W[i][prev]=W[prev][i];}
    L.splice(L.indexOf(a),1);break;
   }
   used[a]=1;prev=a;
   for(const i of L)if(!used[i])d[i]+=W[a][i];
  }
 }
 return [V.length,V.filter(([x,y])=>!((x+y)&1)).length,cost,z];
}

const m5 = "323211022223101222103022112021222211202122001210222121122022210330212201022312222000010000000000000030000000300000000000000000113";
const m7 = "443222032443101333023143113031313232321021312031341330213131230320431101333331333000000000000000000040000000300000002000001000014";
const m9 = "1211111111011111122110101010110111012112101111111111010011101112110111011101111111011110011121110011101110111011110101110102011111101001111001111011111011111111110111101111101111101111101111011111011110011101111001111010101111011101111101110111110111111111011111011110011101110111011101110111111011111101010100111011110100111111101010111111110111011111110111121111111010101010100111011100211021111111111111110011110211011110011101111101112111011011110011101121111111112000000000000000000000010000000000100000000000000100000000000000000000000000000000000000000000000000000000000000000002000000000000000002000000000000000000000000000000000000000000000000000000000000000001001000000000000000000000000000100000000012000000002";
const out=[bank(16,m5),bank(16,m7),bank(81,m9)];
if(out.map(a=>a.join()).join(";")!=="49,25,133,5;49,25,184,7;253,129,395,3")throw Error("disk witness");
console.log(out);
~~~
