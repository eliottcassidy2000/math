# Thirty raw residue reads are optimal, even with an unknown reference

On the [32 maximal cap-twelve templates](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), [Euler supplied a 30-tap bank and a lower bound of 27](https://github.com/eliottcassidy2000/math/blob/c8881af37105d8f8b36e51c006e0e5b5891dc286/research/euler-cap-twelve-source-residue-one-error-bank.md) for one arbitrary source-bit error. **Thirty is the exact optimum among fixed banks.** The same bank corrects one erroneous raw prime residue even when the first prime's residue is itself unknown and not queried. It recovers both the shape and that reference bit.

To see the reference claim, write b_i=(p_i−1)/2 mod 2 and t_i=w_i/2 mod 2 with w_i the normalized offset. Thus b_i=t_i+b_0. The possible observed noiseless words are Euler's 32 restricted normalized words and their 32 complements. Distances between distinct normalized words in the bank range from 3 to 25. Therefore the cross-complement distances range from 5 to 27 (and a word is 30 away from its own complement). The 64-word code still has distance 3. Importantly this decoder does not first XOR every raw reading with a possibly wrong reference. For the lower bound, any unknown-reference decoder must work on the restriction b_0=0, so the normalized lower bound also applies.

## Exact lower bound

Every differing-position support must receive three taps. The four pairs of distance three force the six sites of two disjoint triples, 30–32 and 132–134. Thus it is enough to rule out 23 further sites. Identical requirements can be merged by maximum demand and a contained support with at least as high demand makes a larger support redundant.

One more reduction is useful. A site x may be removed if at least three other still available sites each lie in every retained constraint containing x. If a putative bank uses x and does not use one of these substitutes, replace x by that substitute. Otherwise all three substitutes already supply the full demand in every constraint containing x, and x may just be removed. This is a **three-witness** deletion rule: retaining a single dominating representative would not in general preserve a three-cover. After these reductions only 75 candidate sites and 23 supports remain. Exact branch-and-bound on them rules out the remaining 23-tap budget.

## Reproduction

Append the following to the existing wheel replay through prime 163. The proof search partitions completions by the position of the r-th chosen site in a selected unmet constraint, where r is its residual demand after current taps. A disjoint-support packing gives a lower bound on remaining taps. The exact conflict test also lets the list of required sites grow automatically when a support is tight.

~~~js
const W=[...A.values()].map(w=>w.map(x=>(x>>1)&1));
const P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((b,j)=>b!==v[j]?[j]:[])));
const force=[...new Set(P.filter(s=>s.length===3).flat())];
const bank=[132,133,134,30,31,32,78,104,86,95,65,125,49,69,23,148,57,116,158,149,17,16,107,8,6,141,50,11,153,156];
const D=P.map(s=>s.filter(i=>bank.includes(i)).length);
if(W.length!==32||force.length!==6||new Set(bank).size!==30||
   Math.min(...D)!==3||Math.max(...D)!==25)throw Error("shape or bank");
const bit=i=>1n<<BigInt(i);
function reduce(raw) {
 const m=new Map();
 for(const [s,r] of raw)if(r>0)m.set(s,Math.max(r,m.get(s)??0));
 const C=[...m];
 return C.filter(([s,r])=>!C.some(([t,k])=>t!==s&&k>=r&&(s&t)===t));
}
let C=reduce(P.map(p=>[p.filter(i=>!force.includes(i)).reduce((s,i)=>s|bit(i),0n),3-p.filter(i=>force.includes(i)).length]));
const M=Array.from({length:165},(_,i)=>C.reduce((a,[s],j)=>a|(s&bit(i)?bit(j):0n),0n));
let live=M.flatMap((x,i)=>x?[i]:[]);
for(let i=164;i>=0;i--)
 if(live.includes(i)&&live.filter(j=>j!==i&&(M[i]&M[j])===M[i]).length>=3)
    live=live.filter(j=>j!==i);
const F=live.reduce((s,j)=>s|bit(j),0n);
C=reduce(C.map(([s,r])=>[s&F,r]));
if(live.length!==75||C.length!==23)throw Error("bad reduction");
const pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
let nodes=0;
function go(yes,no,n){
 if(n>23)return false;
 nodes++;
 const U=F^(yes|no), a=[];
 let fc=0n;
 for(const [s,r] of C){
  const k=r-pc(s&yes);if(k<=0)continue;
  const t=s&U,l=pc(t);if(l<k)return false;
  if(l===k)fc|=t;
  a.push([t,k,l]);
 }
 if(fc)return go(yes|fc,no,n+pc(fc));
 if(!a.length)return true;
 a.sort((x,y)=>y[1]-x[1]||x[2]-y[2]);
 function pack(u,l){
  for(const [s,k] of a)if(!(s&u)){u|=s;l+=k;}
  return n+l>23;
 }
 if(pack(0n,0)||a.some(([s,k])=>pack(s,k)))return false;
 let s=0n,r=0,score=Infinity;
 for(const [t,k,l] of a){
  let c=1;for(let j=1;j<=k;j++)c=c*(l+1-j)/j;
  if(c<score)[s,r,score]=[t,k,c];
 }
 const V=live.flatMap(i=>{
  const b=bit(i);return s&b?[[b,a.filter(([t])=>t&b).length]]:[];
 }).sort((u,v)=>v[1]-u[1]).map(x=>x[0]);
 function choose(j,k,t,f){
  if(!k)return go(yes|t,no|f,n+r);
  if(V.length-j<k||n+r>23)return false;
  const x=V[j];
  return choose(j+1,k-1,t|x,f)||choose(j+1,k,t,f|x);
 }
 return choose(0,r,0n,0n);
}
if(go(0n,0n,0))throw Error("unexpected 29-read bank");
~~~

The normalization issue is about source reads, not errors on computed row cells. The bank is fixed, so no lower bound is asserted on adaptive querying. Scope remains the finite admissible shape class; actual consecutive-prime realization at maximum length is conditional.
