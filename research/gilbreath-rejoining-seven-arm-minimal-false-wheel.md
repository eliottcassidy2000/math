# Four through seven rejoining Pascal arms can hide a joint wheel veto

**FINITE-EXACT and a CRT lifting lemma.** Retain the [frozen width-eight 770 stem](https://github.com/eliottcassidy2000/math/blob/f0456ca01bb5e9aa40685cd97d7e6f7832fe33cf/research/gilbreath-first-rejoining-triple-and-quadruple-width-eight.md). Each arm adds two blocks, alternating (E,10)^4 or full E^8, with marks 10 mod 40 and strict first hits at every seam. All arms must share an integer endpoint. "Joint" means their pooled addresses omit a residue at every prime. "Minimal false" means every proper subfamily is joint, but the whole family fills a prime wheel.

| Arms | Least joint cap | Least minimal-false cap | Unique minimal-false exit | Its veto |
|---:|---:|---:|---:|---:|
| 3 | 16,010 (prior) | 49,970 (prior) | 218,640 | 23 |
| 4 | 67,970 (prior) | 110,090 | 453,840 | 37 |
| 5 | 106,250 | 147,890 | 749,520 | 37 |
| 6 | 144,890 | 278,450 | 1,327,440 | 53 |
| 7 | 190,250 | 413,690 | 1,858,320 | 41 |

The new optima in both columns are unique as unordered collections. All arm marks are in the replay. For the seven-arm failure, deleting the seven arms in the stated order leaves safe-origin sets mod 41 equal to {30}, {39}, {21}, {26,29}, {23}, {20}, {24,34}. They are pairwise disjoint: every arm supplies a private residue absent from all other arms. This is the [missing-interaction atlas pattern](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) with a literal wheel: even **all six-arm** tests can miss the seven-arm obstruction.

## Lift a one-wheel pattern while silencing all other wheels

Let p>=7 be prime. Prescribe any finite set of distinct local arm patterns (mask types and mark residues mod p) over the frozen stem, with a common endpoint mod p. Then they lift to actual two-block integer arms with a common integer endpoint, with all hits at depth eight, and with **no veto at any other prime**, for every subset of arms. Thus a p-local minimal-false pattern gives a genuine global minimal-false pattern. This assertion does not bound the cap of the lift.

To prove it, impose conditions at every other odd prime q through 26+15r, except 5, where r is the number of arms. A full gap is set to 0 mod q and an alternating mark to -10 mod q. The full block is stationary; an alternating block toggles between the current seam x and x-10. Both residues already occur in the stem because its final gap is 10. This adds no residues at these primes, including 3. At primes 2 and 5 all physical offsets already vanish. Larger primes cannot fill: the common stem has 25 addresses, each arm adds at most 15 interior addresses, and all share a final address.

Writing a mark as 10+40a, its block advance divided by 4 is 20+40wa, where w=1 for an alternating and w=2 for a full block. Thus the total advance of an arm is 160(1+L) with L=w_1 a+w_2 b. At p the prescribed shared endpoint fixes L mod p. At each q just considered both blocks are stationary in total, so L=-1 mod q. First choose all a by CRT for their required marks; if w_2=2 and w_1=1 also choose a even. Then choose **one** arbitrarily large even L satisfying the common congruences (all named moduli are odd). Set b=(L-w_1 a)/w_2. It is integral, and its residues give exactly the prescribed second marks since w_2 is a unit at all those odd primes. The first a can be chosen large enough to cross the stem height, and then L large enough for every second mark to more than double its first mark. The same modular masks and local tests are therefore retained. This is a one-wheel realization principle for synthetic admissibility, not a construction of consecutive-prime runs.

## Exact replay

Modulo 3 the stem visits normalized residues 0 and 2 and ends at 0; for the following masks a legal full block must be stationary and a legal alternating mark must be 2 mod 3. To see the latter, residue 0 yields four unit filler advances and residue 1 yields two equal consecutive unit steps; both fill. These conditions give progressions 90 or 50 modulo 120. Enumerate all marks under the cap and group by integer endpoint. Store each arm's visited residues as bitsets. A nonlegal proper subset cannot be rescued by more arms. In minimal-false mode check all immediate deletions before testing the whole union. Direct replay rechecks endpoint equality, first-hit depth and all relevant prime wheels from physical gaps rather than the precomputed bitsets. Use Node.js.

```js
const pr=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const P=Array.from({length:145},(_,i)=>i+2).filter(pr);
const mod=(x,p)=>x%p;
const bit=P.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
const all=P.map(p=>(1n<<BigInt(p))-1n);
const tape=(D,t)=>Array.from({length:8},(_,i)=>!t&&i%2?10:D);
const stem=[...tape(50,0),...tape(210,1),...tape(770,0)];
function extend(X,g){const A=[...X];let x=A.at(-1);for(const h of g)A.push(x+=h);return A;}
const X0=extend([0],stem);
const F0=P.map((p,k)=>X0.reduce((a,x)=>a|bit[k][mod(x,p)],0n));
const damage=(A,B)=>A.map((x,i)=>x|B[i]);
function legal(A){for(let i=0;i<P.length;i++)if(A[i]===all[i])return false;return true;}
function arm(cap){
 const bins=new Map();
 for(const a of [0,1])for(let E=a?1650:1610;2*E<cap;E+=120) {
  const X=extend(X0,tape(E,a)).slice(25),x=X.at(-1);
  const A=P.map((p,k)=>X.reduce((v,y)=>v|bit[k][mod(y,p)],F0[k]));
  if(!legal(A))continue;
  for(const b of [0,1])for(let F=(b?90:50)+120*Math.max(0,Math.floor((2*E-(b?90:50))/120)+1);F<=cap;F+=120){
   const B=Array(P.length);
   let bad=false;
   for(let k=0;k<P.length;k++){
    const p=P[k],m=bit[k],f=F%p;let v=A[k],z=x%p;
    for(let j=0;j<8;j++){z+=(!b&&j%2)?10%p:f;if(z>=p)z-=p;v|=m[z];}
    if(v===all[k]){bad=true;break;}B[k]=v;
   }
   if(bad)continue;
   const end=x+(b?8*F:4*(F+10)), L=bins.get(end)||[];
   L.push({a,b,E,F,B});bins.set(end,L);
  }
 }
 return bins;
}
function search(cap,r,phantom){
 const bins=arm(cap);let best=cap,wins=[],checks=0,max=0;
 for(const [end,V] of bins){
  max=Math.max(max,V.length);
  if(V.length<r)continue;
  V.sort((a,b)=>a.F-b.F);
  function rec(S,next){
   if(S.length===r){
    const Y=S.reduce((a,j)=>damage(a,V[j].B),F0);
    const veto=P.filter((_,i)=>Y[i]===all[i]);
    if(phantom?!veto.length:veto.length)return;
    const cost=Math.max(...S.map(j=>V[j].F));
    if(cost<best){best=cost;wins=[];}
    if(cost===best)wins.push({end,veto,arms:S.map(j=>{const {a,b,E,F}=V[j];return [a,b,E,F];})});return;
   }
   for(let j=next;j<V.length&&V[j].F<=best;j++){
    checks++;
    const T=[...S,j]; if(T.length<r){
      if(!legal(T.reduce((a,l)=>damage(a,V[l].B),F0)))continue;
    }else{
      let ok=true;
      for(const l of T)if(!legal(T.filter(m=>m!==l).reduce((a,m)=>damage(a,V[m].B),F0))){ok=false;break;}
      if(!ok)continue;
    }
    rec(T,j+1);
   }
  }
  rec([],0);
 }
 return {best,wins,checks,bins:bins.size,max};
}

const expected=[[5,false,106250,{"end":500880,"veto":[],"arms":[[0,1,17690,53130],[0,0,34850,89090],[0,0,31130,92810],[0,0,25610,98330],[0,0,17690,106250]]}],[6,false,144890,{"end":633360,"veto":[],"arms":[[0,0,49610,107450],[0,0,40730,116330],[0,0,32330,124730],[0,0,30290,126770],[0,0,21410,135650],[0,0,12170,144890]]}],[7,false,190250,{"end":918960,"veto":[],"arms":[[0,0,66770,161690],[0,0,61370,167090],[0,0,52130,176330],[0,0,48290,180170],[1,0,23730,181010],[0,0,39530,188930],[0,0,38210,190250]]}],[4,true,110090,{"end":453840,"veto":[37],"arms":[[0,0,32330,79850],[0,0,16370,95810],[0,0,4610,107570],[0,0,2090,110090]]}],[5,true,147890,{"end":749520,"veto":[37],"arms":[[0,0,59210,126890],[0,0,50450,135650],[0,0,49610,136490],[0,0,42890,143210],[0,0,38210,147890]]}],[6,true,278450,{"end":1327440,"veto":[53],"arms":[[1,0,79170,172250],[1,0,68250,194090],[0,0,105050,225530],[0,0,103730,226850],[0,0,61370,269210],[0,0,52130,278450]]}],[7,true,413690,{"end":1858320,"veto":[41],"arms":[[1,0,79170,304970],[0,0,149930,313370],[0,0,113810,349490],[0,0,113450,349850],[0,0,97490,365810],[0,0,56690,406610],[0,0,49610,413690]]}]];
for(const [r,bad,cap,w] of expected){
 const result=search(cap,r,bad);
 if(result.best!==cap||result.wins.length!==1||JSON.stringify(result.wins[0])!==JSON.stringify(w))
  throw Error(JSON.stringify(result));
 const paths=w.arms.map(([a,b,E,F])=>{
  const g=[...stem,...tape(E,a),...tape(F,b)];
  for(let j=0;j<32;j+=8){
   let v=g.slice(j,j+9),T=v[0];
   for(let i=0;i<8;i++){
    if(v[0]>T)throw Error("early first hit");v=v.slice(1).map((x,k)=>Math.abs(x-v[k]));
   }
   if(v[0]<=T)throw Error("absent first hit");
  }
  return extend([0],g);
 });
 if(paths.some(v=>v.at(-1)!==w.end))throw Error("exit");
 const veto=xs=>P.filter(p=>new Set(xs.flat().map(x=>x%p)).size===p);
 if(String(veto(paths))!==String(w.veto))throw Error("veto");
 for(let i=0;i<r;i++)if(veto(paths.filter((_,j)=>i!==j)).length)throw Error("not minimal");
}

```
