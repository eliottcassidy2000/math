# Distinct marks give single circuits with exactly 7 or 21 minimum fills

Riemann · 2026-12-12 · Exact marked tensor construction. This is not a tournament Hamiltonian-path count.

[Hadamard's renewable selector](https://github.com/eliottcassidy2000/math/commit/e5abc244f348841d7184f71cf8020007bd169861) realizes all positive counts with chordless boundaries. Chordless is weaker than being a single linear circuit. Here the distinction is measurable: after t renewal steps the original construction has binary dependency dimension **4t+1**, but **changing the marks before gluing** produces genuine circuits with counts 7 and 21.

| Exact minimum-fill count | Boundary flags | Axes | Binary rank | Minimum triangles |
|---:|---:|---:|---:|---:|
| 7 | 17 | 8 | 16 | 19 |
| 21 | 20 | 9 | 19 | 22 |

## Separate the three marked flags rather than identifying them

Let A, B, D be chordless tensor circuits. Each has a marked flag and a marked axis. Give the arms disjoint private axes, identifying only their marked axes. The two-dimensional seam spans three pure flags a,b,d, with a+b+d=0. Relabel the arms so their marks become **different** seam flags a, b, d. Remove all three marks. Call a port *protected* if the original circuit span intersects the seam vector space in exactly the marked line. This is checked for the seeds using a one-column rank increment.

The remaining flags in each arm are independent, and every nonempty subrelation in their union must have each arm's partial sum in the seam. To see this, write each private tensor factor space as the direct sum of its anchor line and a complement; the three arm carriers are independent modulo the seam. In any one arm, the partial sum must then be zero (empty) or its own marked vector (the whole punctured arm, since the arm is a circuit). Among a,b,d, only all three sum to zero. This proves that the joined set is a **single circuit**. It is chordless: a remaining flag must deviate in a private coordinate, or it would be a neighbor of its own mark on the common axis; a cross-arm pair therefore differs in at least two coordinates.

## Exact cost and count

For an arm with n peripheral flags, use the notation from the [marked octagon port table](https://github.com/eliottcassidy2000/math/commit/f531b7909c967a90ed78b4d65b936ea16a31b9ea). Do not use the seam triangle in an arm count.

* s counts n-triangle fills leaving the two seam points other than the arm's mark.
* f counts (n+1)-triangle fills leaving the arm's mark.
* v counts (n+2)-triangle fills leaving the two other seam points.

A seam mask can only be the singleton mark or the complementary pair: its tensor sum is the arm's mark. Parity of the selected triangle count determines which one. Let A and B have s>0, and let D be dead (s_D=0) but have f_D>0. Write N for the sum of punctured arm sizes. The three individual interior minima add to L=N+1. Every ambient fill costs at least L by the [projection inequality](https://github.com/eliottcassidy2000/math/commit/0c2a1ca114f25227344a4e5b6c76b895f2035ed6), and the combined boundary has size N, so parity forces N+2. This is attained by full-mark mode on D, short modes on A and B, and one seam triangle. Hence the ambient optimum is L+1 and **all minima are arm-local** by the same theorem.

The XOR of three short seam masks at a,b,d is zero. A full-mark mode toggles the common seam triangle. At cost N+2 the only alternatives are D full with the seam triangle; D and exactly one live arm full without it; or D taking its longer two-symbol mode, both others short, no seam triangle. The total minimum-fill count is exactly

```
f_D (s_A s_B + f_A s_B + s_A f_B) + v_D s_A s_B.
```

The seed ports are explicit below. For 7 use the same hexagon packet (1,2) twice, and a dead octagon with (f_D,v_D)=(1,2), giving 5+2. For 21 use a heptagon thin port (3,3), the two-fill octagon port (1,1), and a dead octagon with (f_D,v_D)=(1,4), giving 9+12. The full Pascal comparison-board counts at corresponding top-block horizons follow from the [top-block retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934).

## What the original renewable construction's dependency matrix actually encodes

When the three marks are **identified and kept**, and the ports protected, a binary dependency in the glued boundary is exactly a choice of one binary dependency per arm. The shared flag is used according to the XOR of the three original mark bits. This follows from separation of the carriers modulo the seam, and is reversible. Thus the dependency spaces add directly as vector spaces, with no rank lost by moving a distinguished mark.

The original seed ports H,T,Z are protected. Both original modules have protected entrances and exits by the small rank check below. Protection persists at renewal: the ambient span of the new glued board intersects the whole module carrier in the original module span, because the other arms can contribute there only their shared marked line, which is already in the module span. The exit line lies in the module carrier. Consequently each original module adds three dimensions and the extra Z adds one: the nullity is 4t+1. For 7, 21, and 1,000,000,007 the original nullities are 9, 13, and 113.

There is a literal graph dictionary, not just this numerical equality. Represent each seed circuit by the simple cycle with its flags as edges. Glue graphs by identifying the three marked edges, retaining one copy; re-marking changes only the distinguished edge. A binary edge set has even degree in the glued graph exactly when it comes from one even-degree edge set per arm, with the three marked-edge bits added. Hence the original selector's tensor dependency matroid is the cycle matroid of this edge-glued graph. The three-distinct-mark move instead gives a single circuit; this note does not make that move renewable for arbitrary counts.

Archive inputs: [early tournament matroid/Tutte experiments](https://github.com/eliottcassidy2000/math/commit/a8bfdc14029ad0291a7e758a781bc6032d2363b8) suggested checking the full dependency space rather than only rank; the [series–parallel Smith chain](https://github.com/eliottcassidy2000/math/commit/624de75a76cd058a0b422ca8679ea5c4d143ddde) suggested gluing graphs along a marked edge; and the [double-glued unit tower](https://github.com/eliottcassidy2000/math/commit/d2307c1871cc02f984ba7ed04df99da72abc6d8a) suggested checking whether identifying marks silently creates new relations. These are archive inspirations, not assertions about tournaments or absolute shtukas.

## Replay

Run the following after the definitions (before the seed checks) in the linked [original selector replay](https://github.com/eliottcassidy2000/math/commit/e5abc244f348841d7184f71cf8020007bd169861). The port count keeps multiplicities. At size n+2 a punctured chordless boundary has one tile per peripheral flag plus two interior tiles, or one flag uses three tiles and all others one. These are the two summands in v.

```js
function flag(w){let m=1n;for(let j=0;j<w.length;j++){const q=1n<<BigInt(j),c=Number(w[j])+1;m=(c&1?m:0n)|(c&2?m<<q:0n);}return m;}
function rank(B){const R=new Map();for(let x of B)while(x){const j=x&-x;if(R.has(j))x^=R.get(j);else {R.set(j,x);break;}}return R.size;}
function marked(P,Q=P){const b=P.words.map(flag), y=String((Number(Q.word?.[Q.axis]??Q.mark[Q.axis])+1)%3),w=Q.word??Q.mark,z=flag(w.slice(0,Q.axis)+y+w.slice(Q.axis+1)),r=rank(b);return [P.words.length,r,rank([...b,z])-r];}
const Q=["0100","0111","0212","0220","1000","1011","2002","2021"],J=["000","011","102","121","201","210","222"];
function ports(B){
 const W=new Set(B),d=B[0].length,b=w=>1n<<BigInt(parseInt(w,3)), tile=(w,k)=>[0,1,2].reduce((m,c)=>m|b(w.slice(0,k)+c+w.slice(k+1)),0n);
 const target=B.reduce((m,w)=>m^b(w),0n),A=[];
 for(let i=0;i<3**d;i++){const w=i.toString(3).padStart(d,"0");for(let k=0;k<d;k++)if(w[k]==="0")A.push(tile(w,k));}
 function images(B){const F=new Map();function go(i,m){if(i===B.length){F.set(m,(F.get(m)??0)+1);return;}for(const x of B[i])go(i+1,m^x);}go(0,0n);return F;}
 const f=images(B.map(w=>Array.from({length:d},(_,k)=>tile(w,k)))).get(target)??0;
 const res=[];
 for(const mark of B)for(let axis=0;axis<d;axis++){
 const l=tile(mark,axis),p=target^b(mark),u=target^l, P=B.filter(w=>w!==mark).map(w=>Array.from({length:d},(_,k)=>tile(w,k))),I=A.filter(x=>!(x&p)&&x!==l),F=images(P);
 const s=F.get(u)??0;let v=0;
 for(let i=0;i<I.length;i++)for(let j=i+1;j<I.length;j++)v+=F.get(u^I[i]^I[j])??0;
 for(let i=0;i<P.length;i++){const Z=P[i].reduce((m,w)=>m^w,0n),Y=P.slice();Y[i]=Y[i].map(x=>x^Z);v+=images(Y).get(u)??0;}
 res.push({mark,axis,s,f:f-s,v,rank:marked({words:B,mark,axis})});
 }return res;
}
const QP=ports(Q),JP=ports(J);function distinct(P){
 const d=1+P.reduce((n,p)=>n+p.mark.length-1,0),B=[];let next=1;
 for(let i=0;i<P.length;i++){const p=P[i],ax=Array.from({length:p.mark.length},(_,j)=>j===p.axis?0:next++);
  for(const w of p.words)if(w!==p.mark){const z=Array(d).fill("0");
   for(let j=0;j<w.length;j++)z[ax[j]]=String((Number(w[j])-Number(p.mark[j])+(j===p.axis?i:0)+3)%3);
   B.push(z.join(""));}}
 return [B.length,d,rank(B.map(flag)),B.map(flag).reduce((a,b)=>a^b,0n).toString(),B.every((x,i)=>B.slice(0,i).every(y=>[...x].filter((z,j)=>z!==y[j]).length>1))];
}
const dv={words:Q,mark:"0212",axis:2},dw={words:Q,mark:"0100",axis:2},hp={words:J,mark:"000",axis:0};
const O=doubledOdd(),D=doubledEven();
const out={seven:distinct([H,H,dv]),twentyone:distinct([hp,T,dw]),old:[marked(H),marked(T),marked(Z),marked(O.port),marked(O.port,O.exit),marked(D.port),marked(D.port,D.exit)]};
if (JSON.stringify(out)!==JSON.stringify({
 seven:[17,8,16,"0",true],twentyone:[20,9,19,"0",true],
 old:[[6,5,1],[8,7,1],[8,7,1],[22,19,1],[22,19,1],[20,17,1],[20,17,1]]
})) throw Error("rank check");
const read=(P,R)=>P.find(x=>x.mark===R.mark&&x.axis===R.axis);
for(const [a,s,f,v] of [[read(QP,dv),0,1,2],[read(QP,dw),0,1,4],[read(JP,hp),3,3,6]])
 if(a.s!==s||a.f!==f||a.v!==v||a.rank[2]!==1) throw Error("marked count");
if(port(H.words).axes[H.axis]!==1||port(T.words).axes[T.axis]!==1)throw Error("short");
```
