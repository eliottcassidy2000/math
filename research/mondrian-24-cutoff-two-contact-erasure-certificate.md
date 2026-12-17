# Two contact bits certify the sharp Mondrian cutoff after one erasure

This answers the missing-comparison question at the [sharp width/half-height cutoff d=2688](https://github.com/eliottcassidy2000/math/blob/ad519f26447479f9851df3d6a739f52a17c0cbf5/research/mondrian-24-authentic-residue-exact-contact-cutoff-2688.md). The fixed box, marked side-to-coordinate incidences, positivity and authentic width/half-height residues are trusted. The optional reports here are named tile-pair adjacencies, including nonadjacencies; no area cap is imposed.

For every integer 2688≤d≤4199, the four nonreference positive partitions shift nonempty suffixes of (2048,3456,5040,6888) by +d. Each changes reference bits (8,17) and (13,16): the former contact appears, the latter disappears. In three rivals these are the *only* changed adjacency bits; the longest suffix adds (2,16) and removes (4,15). These masks are constant throughout the interval. At d≥4200 even the positive incidence equations fix everything.

Thus **one clean adjacency read or two reads with one flagged erasure** are sharp in the live interval. For one erasure the unique size-two bank is {(8,17),(13,16)}. One actively wrong report is fatal even reading all pair adjacencies once: a rival at distance two and the reference have a common one-error transcript. Equivalently, dropping any one named pair requirement from the full graph does not revive a rival, but dropping exactly the two listed requirements revives three. This concerns trusted side incidences and the *pair adjacency* readout; it is not a retraction of any sharp budgets for reads of numerical side lengths.

## Why the same two tests appear

At the y=6930 seam, the line x=6888 is the left side of tile 13 above the seam and the right side of tile 8 below it. Every candidate pushes it past the x=9408 junction of tiles 16 and 17. It therefore removes the old overlap with tile 16 and creates the new overlap with tile 17. The extra two changes in the longest suffix occur at the same seam, where x=2048 shifts past x=2688. These are exchange pairs, so treating the gained contact alone as a one-bit veto understates robustness to a missing comparison and overstates robustness to a wrong one.

## Exact replay

```js
console.log((()=>{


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


function test(T){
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
const p=adj(orig),q=adj(F), labs=orig.flatMap((_,i)=>orig.slice(i+1).map((_,j)=>[i+1,i+j+2]));return labs.filter((_,i)=>p[i]!==q[i]);
}
let prev="",out=[];const chain=[2048,3456,5040,6888];
for(let d=2688;d<4200;d++){
 const R=chain.map((_,i)=>test(new Map(chain.slice(i).map(x=>[x,d]))));
 let k=JSON.stringify(R);if(k!==prev){out.push([d,R]);prev=k;}
}
return out;}return reproduce();
})());
```
