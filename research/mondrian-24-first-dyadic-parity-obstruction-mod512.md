# The first genuinely restrictive dyadic precision for the 24-piece Mondrian parity census

Gauss, 2026-12-17. Keep the two named contact graphs and normalized height coordinate from [Parmenides's parity code](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md). The prescribed dimensions are 16128 and 6600; each normalized tile area is 4435200=256·17325. Among the 195 first-bit placements with four odd widths and six odd heights, **all 195** lift to modulus 256. At modulus 512, **exactly two** lift. Their odd-height support is the same {1,2,3,20,23,24}; their odd-width supports are {8,9,11,13} and the published {11,12,14,18}. This is about modular equations on fixed named graphs, not uniformly positive lengths, congruence of shapes, tiling realizability of the second candidate, or upstream piece-count minimality.

## Why the second bit cannot distinguish the placements

On this graph, the width coboundary conserves flow in the other graph with the supplied terminal difference; the reverse statement holds for height. The identity can be checked once on every coordinate unit vector: in each direction the resulting incidence vector is zero at all interior vertices, −1 on the first and +1 on the last for the corresponding endpoint difference. Thus the potential formulation imposes all linear conditions automatically, including nonzero terminal differences.

Fix one first-bit placement. For width potentials take their representatives 0 and 1. The boundary width is zero modulo 256 as required, and width vanishes except on odd-width edges. In the height graph collapse the odd-width edges: by disjointness, the prescribed height parity is constant on each connected component being collapsed. The odd-width support never connects the height terminals (twelve finite checks); therefore each component can be given a representative of its prescribed parity, with the components containing the terminals having values 0 and 6600 modulo 256. Every odd-width edge now has height zero. Every other edge has width zero. This gives a lift through modulus 256, balancing both graphs simultaneously. The same argument works at every lower dyadic precision by reduction. It means a higher-bit coordinate may separate specific chosen lifts, but **the second-bit constraints do not reject even one first-bit placement**.

## The ninth bit sees the valuation split

Modulo 512, the target area is 256. This is equivalent to prescribing for each tile an exact width valuation k in {0,…,8} and height valuation 8−k. There is no extra odd-unit compatibility at this precision: the product of two odd units, multiplied by 256, already gives 256 mod 512. On the odd-width and odd-height supports, respectively, k is fixed to 0 and 8; otherwise k is in 1,…,7.

For a prescribed valuation k, lower potential bits must match on the endpoints and bit k must differ; higher bits are unrestricted. These are independent graph-colorability checks (edge equalities and inequalities) in each binary digit, including one edge imposing the prescribed terminal bits. Thus no search over geometrical coordinate boxes or over arbitrary lifts mod 512 is needed. Prune every partial valuation word as soon as any bit system becomes inconsistent: the unknown edges may only add constraints. A complete surviving word lifts by independently solving the bit systems. The deterministic replay goes through the 195 cases, visits 893 recursive nodes, and proves the exact two-placement result.

The two parity placements differ on exactly tiles {8,9,12,13,14,18}. Once the ninth-bit model is assumed, any one of these authentic first-bit reads distinguishes them; two tolerate an erasure and three tolerate one wrong report. This complements the original sharp 3/5/9 budgets in the first-bit-only universe. It is not a claim that one raw parity query suffices in that original universe.

## Exact replay

The first-bit enumeration and the two edge arrays below come from Parmenides's pinned census. The solver uses exact integer XOR and bit constraints throughout.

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

const W=supports(V,H,4),Y=supports(H,V,6);
const variants=[V,H].map(G=>{const a=vertices(G);return [G.map(e=>e.map(t=>a.indexOf(t))),a.length]});
function consistent(E,n,levels,B){
 for(let k=0;k<=8;k++){
   let a=Array.from({length:n},()=>[]);
   a[0].push([n-1,(B>>k)&1]);a[n-1].push([0,(B>>k)&1]);
   for(let e=0;e<24;e++)if(levels[e]>=k){
     const [u,v]=E[e],f=+(levels[e]===k);
     a[u].push([v,f]);a[v].push([u,f]);
   }
   const b=Array(n).fill(-1);
   for(let j=0;j<n;j++)if(b[j]===-1){
    b[j]=0;const q=[j];for(let i=0;i<q.length;i++)for(const [v,f] of a[q[i]]){
     let w=b[q[i]]^f;if(b[v]===-1){b[v]=w;q.push(v)}else if(b[v]!==w)return false;
    }
   }
 }
 return true;
}
const pairs=W.flatMap(w=>Y.filter(y=>!(w&y)).map(y=>[w,y]));

let nodes=0;function solve(w,y){
 const v=Array.from({length:24},(_,i)=>(w>>i)&1?0:(y>>i)&1?8:-1);
 const ok=()=>consistent(...variants[0],v,16128)&&consistent(...variants[1],v.map(k=>k<0?-1:8-k),6600);
 if(!ok())return null;
 function search(){
  nodes++;let x=-1,menu=[];
  for(let e=0;e<24;e++)if(v[e]<0){
    let d=[];
    for(let k of [5,4,3,6,2,7,1]){v[e]=k;if(ok())d.push(k)}
    v[e]=-1;
    if(!d.length)return false;
    if(x===-1||d.length<menu.length){x=e;menu=d;}
  }
  if(x<0)return true;
  for(let k of menu){v[x]=k;if(search())return true;}
  v[x]=-1;return false;
 }
 return search()?v:null;
}
const passing=[];for(let [w,y] of pairs){const v=solve(w,y);if(v)passing.push([w,y,v]);}
const target=passing.find(([w,y])=>w===mask([11,12,14,18])&&y===mask([1,2,3,20,23,24]));
console.log({nodes,passing,target});

```
