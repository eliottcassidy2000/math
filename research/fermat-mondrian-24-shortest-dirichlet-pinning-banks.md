# Shortest directed pinning certificate at modulus 8192

Weil's [authentic-coordinate stability ladder](https://github.com/eliottcassidy2000/math/blob/a51436fece2db010eafc3072b447c4389ba801a9/research/mondrian-24-authentic-coordinate-bits-sharp-area-stability.md) pins the published Mondrian chart at modulus 8192 using directed short edges. The sharp certificate size in this specific **two-sided short-path model** is 14 width edges and 13 half-height edges if charged separately, or **21 tile labels** if a read gives both side residues. There are precisely five width minima, two half-height minima, and two joint tile minima. The two joint banks omit respectively {12,14,19} and {12,13,19}.

## Why this is an edge-cover test

Normalize the two coordinate axes as usual, using half-height on the height graph. An authentic directed edge of length ≤8192 and a positive rival length of the same residue show that the shift at the head is at least the shift at the tail. This holds even for the residue-zero length 8192, whose first positive representative is 8192. A directed path from the fixed lower terminal and a directed path to the fixed upper terminal force zero shift. Both paths exist for every vertex exactly when every nontop vertex has a selected outgoing edge and every nonbottom vertex has a selected incoming edge: the orientation is acyclic, so following edges cannot stop except at a terminal.

Thus each directed axis is an edge cover with two copies of its interior vertices, one for each direction requirement. In the joint model a tile covers up to four requirements, two per short axis. A minimum residual-cover recurrence picks one still-uncovered requirement and branches on an incident tile; the recurrence therefore certifies optimality and gives all ties. This is a minimum certificate for the short-path argument, not a lower bound against arbitrary global recovery procedures using contact, area, and positivity together.

## Exact joint replay

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]], V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const masks=Array(24).fill(0n), names=[];
for(const [g,d] of [[V,1],[H,2]]){
  const v=[...new Set(g.flat())].sort((a,b)=>a-b), b=names.length;
  names.push(...v.slice(0,-1),...v.slice(1));
  for(const [i,[a,c]] of g.entries()) if((c-a)/d<=8192){
    masks[i]|=1n<<BigInt(b+v.indexOf(a));
    masks[i]|=1n<<BigInt(b+v.length-2+v.indexOf(c));
  }
}
const all=(1n<<BigInt(names.length))-1n,M=new Map;
const options=names.map((_,k)=>masks.flatMap((m,j)=>m>>BigInt(k)&1n?[j]:[]));
function dp(b){
  if(!b) return [0,new Set([0])];
  if(M.has(b))return M.get(b);
  let O;
  for(let k=0;k<options.length;k++) if(b>>BigInt(k)&1n && (!O||options[k].length<O.length)) O=options[k];
  let n=99,A=new Set;
  for(const j of O){
    const [a,C]=dp(b&~masks[j]);
    if(a+1>n)continue;
    if(a+1<n){n=a+1;A=new Set;}
    for(const c of C)A.add(c|1<<j);
  }
  const out=[n,A];M.set(b,out);return out;
}
const [n,A]=dp(all);
if(n!==21 || A.size!==2)throw Error("pinning cover");
```
