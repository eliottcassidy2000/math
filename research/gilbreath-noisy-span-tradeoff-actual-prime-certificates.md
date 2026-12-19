# All noisy span-tag thresholds are sharp on actual primes

The [wheel upper bounds](https://github.com/eliottcassidy2000/math/blob/ec660c869024aaeab40a152ad4325dd3b7c62976/research/gilbreath-five-span-symbols-actual-prime-clique.md) for first-positive-hot labels already have matching **unconditional consecutive-prime** lower bounds at every transition. In the same cap-14 model at width at least five (at most two gaps above 8), with trusted parity and direction log and exactly D available fresh locations before any answers, the minimum span alphabet for distance D is 2, 3, 4, 5 in the ranges 1–6, 7–8, 9–12, and ≥13. The fault interpretation is D=2t+e+1. This lower bound is for fixed tags of the compressed span and nonadaptive fresh locations as in the upper theorem.

The finite certificates are a three-span obstruction at D=1 and cliques of sizes three, four, five at D=7,9,13 respectively. The first obstruction is genuinely about a whole fiber: the three words have no common cell separating all unlike-label pairs. For the other thresholds every named clique edge has a pair whose full distance is <D. Unconditional trial division below verifies marked primes and all interlopers, so the argument does not promote a wheel template to an actual witness without checking it. Monotonicity in D and the wheel upper bounds finish.

```js
const cert=[[1,[[3,7,9]],[[[18041,[1,2,1,5,1]],[6323,[3,4,3,5,3]],[426383,[3,6,3,7,3]]]]],[7,[[7,9],[8,9],[7,8]],[[[6323,[3,4,3,5,3]],[426383,[3,6,3,7,3]]],[[34721,[4,5,4,5,1]],[424121,[4,5,4,5,3]]],[[86837,[3,4,3,2,4]],[6977,[3,4,3,2,6]]]]],[9,[[7,9],[6,9],[6,8],[6,7],[8,9],[7,8]],[[[6323,[3,4,3,5,3]],[426383,[3,6,3,7,3]]],[[1871,[1,2,1,5,6]],[12497,[3,4,3,5,6]]],[[20873,[3,4,5,1,2]],[26393,[3,4,5,3,4]]],[[13903,[2,3,4,5,1]],[15073,[2,3,4,5,3]]],[[34721,[4,5,4,5,1]],[424121,[4,5,4,5,3]]],[[86837,[3,4,3,2,4]],[6977,[3,4,3,2,6]]]]],[13,[[7,9],[6,9],[4,6],[4,7],[6,8],[4,8],[6,7],[8,9],[7,8],[4,9]],[[[6323,[3,4,3,5,3]],[426383,[3,6,3,7,3]]],[[1871,[1,2,1,5,6]],[12497,[3,4,3,5,6]]],[[1597,[2,3,1,2,3]],[10313,[4,5,1,2,3]]],[[90001,[3,2,3,1,2]],[10303,[5,4,5,1,2]]],[[20873,[3,4,5,1,2]],[26393,[3,4,5,3,4]]],[[65707,[3,2,1,5,1]],[578563,[5,4,3,5,3]]],[[13903,[2,3,4,5,1]],[15073,[2,3,4,5,3]]],[[34721,[4,5,4,5,1]],[424121,[4,5,4,5,3]]],[[86837,[3,4,3,2,4]],[6977,[3,4,3,2,6]]],[[1277,[1,2,3,1,3,2]],[1174463,[3,4,5,1,5,4]]]]]];
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
function read(s,w){
 let p=s,P=new Set([p]);for(const a of w){p+=2*a;P.add(p);}
 for(let n=s;n<=p;n++)if(prime(n)!==P.has(n))throw Error("prime window");
 if(w.length<5||w.some(a=>a>7)||w.filter(a=>a>4).length>2)throw Error("cap");
 let b=w, bits=[], key=w.map(x=>x&1).join("")+"/", hot=0, depth=0;
 while(b.length){
   if(depth&&!hot&&b[0]>1)hot=depth;
   bits.push(...b.map(x=>(x>>1)&1));
   const d=b.slice(1).map((x,i)=>x-b[i]);
   key+=d.map(x=>1+Math.sign(x)).join("");
   b=d.map(Math.abs);depth++;
 }
 return {bits,key,hot,S:w.reduce((s,x)=>s+(x>>1),0)};
}
for(const [D,edges,witness] of cert){
 for(let i=0;i<edges.length;i++){
  const r=witness[i].map(([x,w])=>read(x,w)), S=[...new Set(r.map(x=>x.S))].sort((a,b)=>a-b);
  if(S.join()!==edges[i].join()||r.some(x=>x.key!==r[0].key))throw Error("mark");
  let c=r[0].bits.map(()=>1), pairs=0;
  for(let j=0;j<r.length;j++)for(let l=j+1;l<r.length;l++)if(r[j].hot!==r[l].hot){
   pairs++;c=c.map((x,z)=>x&(r[j].bits[z]^r[l].bits[z]));
  }
  if(!pairs||c.reduce((x,y)=>x+y,0)>=D)throw Error("support");
 }
 if(D===1){if(edges.length!==1||edges[0].length!==3)throw Error("hyperedge");}
 else {
  const V=[...new Set(edges.flat())];
  if(V.length!==({7:3,9:4,13:5})[D]||edges.length!==V.length*(V.length-1)/2||
    new Set(edges.map(x=>x.join())).size!==edges.length||edges.some(e=>e.length!==2))
    throw Error("clique");
 }
}
```
No statement here concerns the prime-2 wall or proves Gilbreath.
